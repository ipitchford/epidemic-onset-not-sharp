"""Independent high-precision check using a duration mixture and an infection queue.
Python standard library only. No input from the interval program is used to
compute the numerical results. Its CSV is read only for the final comparison.
"""
from decimal import Decimal as R, getcontext
from functools import lru_cache
from pathlib import Path
from itertools import combinations
from collections import Counter
from math import perm
from fractions import Fraction
import csv
import sys

getcontext().prec = 52
ZERO, ONE = R(0), R(1)
EPS = R('1e-32')
HERE = Path(__file__).resolve().parent
DATA = Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent.parent/'supplement'


@lru_cache(None)
def midpoints(n):
    # A common multiplicative normalisation of the density cancels.
    x = [R(i)+R('0.5') for i in range(n)]
    shape = [((z.ln()*3-z)/2).exp() for z in x]
    assert shape.index(max(shape)) == 3
    peak = max(shape)
    return tuple(a/peak for a in shape)


def opportunities(D,n):
    # K counts age slots in which transmission can be attempted. Conditional on
    # surviving to the last possible slot the final ordering coin still applies.
    q = ONE-ONE/D
    masses = [(ONE-q)/2]
    at_least = (1+q)/2
    for k in range(1,n):
        masses.append(at_least*(1-q))
        at_least *= q
    masses.append(at_least)
    assert abs(sum(masses)-1)<EPS
    return masses


def latent(profile):
    cumulative_no_success=ONE
    yield ZERO
    for p in profile:
        cumulative_no_success *= 1-p
        yield 1-cumulative_no_success


def tables(weights, profile):
    # For d unvisited neighbours, get the probability that a PARTICULAR
    # j-subset receives infection and that none of the other d-j receives it.
    vals = list(latent(profile))
    table = {}
    for d in range(8):
        for j in range(d+1):
            table[d,j] = sum(w * (v**j if j else 1) *
                             ((1-v)**(d-j) if j<d else 1) for w,v in zip(weights,vals))
    return table


def fit(c,D,n):
    mass = opportunities(D,n)
    shape = midpoints(n)
    constant = [c]*n
    a = tables(mass,constant)
    target = a[1,1]
    left, right = ZERO, ONE
    for _ in range(115):
        h = (left+right)/2
        T = sum(w*x for w,x in zip(mass,latent(h*v for v in shape)))
        if T < target: left=h
        else: right=h
    scale = (left+right)/2
    assert R('1e-8') < scale < R('.999')
    front = [scale*v for v in shape]
    b = tables(mass,front)
    assert abs(b[1,1]-target)<EPS
    return scale,a,b,constant,front


def explore(n,edges,table):
    adj = [0]*n
    for mark,(i,j) in zip(edges,combinations(range(n),2)):
        if mark=='1':
            adj[i] |= 1<<j
            adj[j] |= 1<<i
    @lru_cache(None)
    def further(waiting,unseen):
        if not waiting or not unseen:
            return ZERO
        origin = waiting & -waiting
        waiting ^= origin
        candidates = unseen & adj[origin.bit_length()-1]
        d = candidates.bit_count()
        value = ZERO
        add = candidates
        while True:
            j = add.bit_count()
            value += table[d,j]*(j+further(waiting|add,unseen^add))
            if not add: break
            add = (add-1)&candidates
        return value
    full = (1<<n)-1
    count = 1+sum(further(1<<i,full^(1<<i)) for i in range(n))/n
    escape = 1-sum(table[bits.bit_count(),0] for bits in adj)/n
    return count, escape


def late(D,profile):
    # Separate sums for lengths 1..6 of simple paths whose first possible
    # arrival is later than step 200. Convolve unconditional delay masses
    # retaining a separate bin for all sums exceeding 200.
    remaining = ONE
    delay = []
    for i,p in enumerate(profile,1):
        delay.append((i,remaining*p*(1-ONE/(2*D))))
        remaining *= (1-p)*(1-ONE/D)
    weights = [ONE]+[ZERO]*201
    bound = ZERO
    for k in range(1,7):
        nxt = [ZERO]*202
        for i,w in enumerate(weights):
            if not w: continue
            for j,v in delay:
                nxt[min(i+j,201)] += w*v
        weights=nxt
        bound += perm(6,k)*weights[201]
        yield bound


def compare():
    with (DATA/'graphs.csv').open() as f:
        graphs = [(int(b['n']),b['upper'],int(b['count'])) for b in csv.DictReader(f)]
    rows = {}
    regime_check = {}
    unweighted = Counter()
    forest_extra = Counter()
    max_loss = [ZERO,ZERO]
    counts, diagnostic, discordant = Counter(),Counter(),Counter()
    smallest = [ONE,ONE]
    for D in range(7,15):
        for j in range(2,7):
            c = R(j)/20
            alpha,a,b,const,front = fit(c,D,199)
            losses = [list(late(D,z)) for z in (const,front)]
            k3=2*a[1,1]*(a[2,2]-b[2,2])
            k8=explore(8,'1'*28,b)[0]-explore(8,'1'*28,a)[0]
            esc2=a[2,0]-b[2,0]
            assert front[0]<c and k8<0 and esc2*k3>0
            regime_check[D,c]=(front[0],esc2,k3,k8)
            for i in (0,1): max_loss[i] = max(max_loss[i],losses[i][-1])
            for n,edges,w in graphs:
                mean0,esc0 = explore(n,edges,a)
                mean1,esc1 = explore(n,edges,b)
                diff, de = mean1-mean0,esc1-esc0
                # Two-sided uncapped check. For a sign after censoring, use
                # the maximum possible loss on the adverse side only.
                low,high = diff-losses[1][n-2],diff+losses[0][n-2]
                s = '+' if low>EPS else '-' if high<-EPS else '?'
                se = '+' if de>EPS else '-' if de<-EPS else '?'
                for k,(x,d) in enumerate(((s,diff),(se,de))):
                    if x!='?': smallest[k]=min(smallest[k],abs(d))
                counts[s,se] += w
                if s!='?':
                    unweighted[s,se]+=1
                else:
                    # Verify the forest classification for this dataset.
                    deg=[0]*n
                    for bit,(u,v) in zip(edges,combinations(range(n),2)):
                        if bit=='1':
                            deg[u]+=1
                            deg[v]+=1
                    if max(deg)<=1:
                        assert se=='?'
                    else:
                        assert sum(deg)==2*max(deg) and se!='?'
                        if se=='-': forest_extra[D,c]+=w
                if D==7 and j==2: diagnostic[s,se]+=w
                if {s,se}=={'+','-'}: discordant[D,c]+=w
                rows[D,c,n,edges] = (alpha,diff,de,s,se,w)
    print('Rows',len(rows),'weighted cells',sum(counts.values()))
    print('Unweighted resolved signs',dict(unweighted))
    print('Positive triangle counts (K8 always negative)',sum(z[2]>0 for z in regime_check.values()))
    print('Extra exact capped discordances on stars',sum(forest_extra.values()),
          'including',forest_extra[7,R('.1')],'at D=7, c=.1')
    print('All (mean, escape) signs',dict(counts))
    print('D=7, c=.1 (mean, escape) signs',dict(diagnostic))
    print('Discordant labels by (D,c)',dict(discordant),'total',sum(discordant.values()))
    print('Maximum positive-convolution bounds, deficit in expected count at 200 (constant, front):')
    print(*[format(v,'.12E') for v in max_loss])
    print('Minimum resolved uncensored magnitudes (mean, escape)',*[format(v,'.12E') for v in smallest])
    assert max_loss[0] < R('1.79178102e-7') and max_loss[1] < R('5.5e-14')
    # Only now read the primary program's intervals.
    with (DATA/'profile_grid.csv').open() as f:
        for r in csv.DictReader(f):
            row=rows.pop((int(r['D']),R(r['c']),int(r['n']),r['upper']))
            for value,key in zip(row[:3],('alpha','gap','escape_gap')):
                assert R(r[key+'_low'])<=value<=R(r[key+'_high']), (r,value)
            assert row[3:]==(r['sign'],r['escape_sign'],int(r['count'])), (r,row)
    assert not rows
    if (DATA/'grid_test.csv').exists():
        with (DATA/'grid_test.csv').open() as f:
            for r in csv.DictReader(f):
                cc=R(r['c'])
                day,e,k3,k8=regime_check.pop((int(r['D']),cc))
                assert day<=R(r['first_day_upper'])<cc
                for v,z in ((e,'H2_gap'),(k3,'K3'),(k8,'K8')):
                    assert R(r[z+'_low'])<=v<=R(r[z+'_high'])
        assert not regime_check
        print('Additional K3/K8 grid and first-day checks passed.')
    print('All independent values and sign checks agree with all CSV rows.')


def triangle():
    for n in [199,200]:
        for c in (R('.1239388'),R('.1239389')):
            alpha,a,b,const,front=fit(c,7,n)
            # Direct path inclusion-exclusion in K3. Two alternatives for
            # each destination use either one edge or two edges.
            T=a[1,1]
            delta=2*T*(a[2,2]-b[2,2])
            by_queue=explore(3,'111',b)[0]-explore(3,'111',a)[0]
            assert abs(delta-by_queue)<EPS
            print('Triangle',n,'D=7, c',c,'front minus constant',format(delta,'.17E'))
            assert (delta>0)==(c==R('.1239388'))


def forest_bound():
    # A path of length two has 198 ordered compositions of 201 into
    # summands in 1..199. After cancelling the common recovery terms,
    # their constant-profile mass is at least 198 (.3)^2 (.7)^199.
    F=Fraction
    lower = 198*F(3,10)**2*F(7,10)**199
    # The time-j peaked tail bound has ratio at most .61*(201/200)^5.
    assert F(61,100)*F(201,200)**5<F(63,100)
    upper = 4*200*F(201,2)**4*F(61,100)**201/F(37,100)
    assert upper/lower<F(6,1000)
    print('Peaked/constant two-step late loss strictly below 0.006.')


if __name__=='__main__':
    triangle()
    forest_bound()
    compare()
