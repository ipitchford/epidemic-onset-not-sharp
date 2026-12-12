"""Exact directional signs on household graphs, using only Python 3.9+.

Inputs in this directory: graphs.csv, and optionally asymmetry.csv for checks.
Output columns coeff_j are ascending powers of r for P(i reaches j)-P(j reaches i)
multiplied by [product_{d=1}^{n-1}(1+dr)]^(n-1). Vertices are numbered from zero.
The rate is the contact-to-recovery ratio in homogeneous Markov SIR.
"""
import csv
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE if (HERE/'graphs.csv').exists() else HERE.parent/'evidence'


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def scaled_gaps(N, r):
    """Evaluate all cleared polynomials at a nonnegative INTEGER rate."""
    n = len(N)
    full = (1 << n)-1
    D = prod(1+d*r for d in range(1,n))
    # F[W][v] = D^|W| P(reached set from v equals W).
    # Splitting a closed cut by the exact reached subset T adds one
    # factor 1/(1+d*r) for each vertex outside T but inside W. Therefore
    # scaling introduces a polynomial of degree at most (n-1)|W|.
    F = [[0]*n for _ in range(full)]
    nohit = [[0]*n for _ in range(n)]
    for W in range(1,full):
        U = full ^ W
        factors = {v:D//(1+r*bin(N[v]&U).count('1')) for v in vertices(W)}
        total = prod(factors.values())
        for v in factors:
            F[W][v] = total
        T = (W-1)&W
        while T:
            weight = prod(factors[u] for u in vertices(W^T))
            for v in vertices(T):
                F[W][v] -= F[T][v]*weight
            T = (T-1)&W
        # Sum only over proper subsets W, so a common denominator D^(n-1)
        # suffices. The degree of each cleared gap is at most (n-1)^2.
        for v in factors:
            assert F[W][v] >= 0
            w = F[W][v] * D**(n-1-len(factors))
            for u in vertices(U):
                nohit[v][u] += w
    return {(i,j):nohit[j][i]-nohit[i][j] for i,j in combinations(range(n),2)}


def interpolate(values):
    """Newton forward differences in the integer falling-factorial basis."""
    coefficients = [0]*len(values)
    basis = [1]
    for k in range(len(values)):
        quotient, remainder = divmod(values[0], factorial(k))
        assert remainder == 0
        for j,b in enumerate(basis):
            coefficients[j] += quotient*b
        basis = [x-k*y for x,y in zip([0]+basis,basis+[0])]
        values = [b-a for a,b in zip(values,values[1:])]
    return coefficients


def evaluate(coeffs, r, n):
    val = Q(0)
    for c in reversed(coeffs):
        val = val*r+c
    return val/prod(1+d*r for d in range(1,n))**(n-1)


def sign(x):
    return int(x>0)-int(x<0)


def analyse(n, upper):
    N = [0]*n
    edges = list(combinations(range(n),2))
    assert len(edges)==len(upper) and set(upper)<={'0','1'}
    for (i,j), b in zip(edges,upper):
        if b=='1':
            N[i] |= 1<<j
            N[j] |= 1<<i
    diamonds = []
    for S in combinations(range(n),4):
        W = sum(1<<v for v in S)
        degree = {v:bin(N[v]&W).count('1') for v in S}
        if sum(degree.values())==10:
            diamonds.append(degree)
    values = [scaled_gaps(N,r) for r in range((n-1)**2+1)]
    rows = []
    for i,j in edges:
        c = interpolate([row[i,j] for row in values])
        signs = {sign(x) for x in c if x}
        assert len(signs)<=1, (n,upper,i,j,c)
        direction = next(iter(signs),0)
        motif = sum(d[i]-d[j] for d in diamonds if i in d and j in d)
        delta = bin(N[i]).count('1') - bin(N[j]).count('1')
        rows.append((i,j,direction,motif,delta,c))
    return diamonds,rows


def main():
    with (DATA/'graphs.csv').open() as f:
        graphs = list(csv.DictReader(f))
    checks = {}
    if (DATA/'asymmetry.csv').exists():
        with (DATA/'asymmetry.csv').open() as f:
            checks = {(int(b['n']),b['upper'],Q(b['rate'])):b for b in csv.DictReader(f)}
    cross = Counter()
    pair_cross = Counter()
    degree_cross = Counter()
    total = Counter()
    max_degree = max((int(g['n'])-1)**2 for g in graphs)
    with (HERE/'all_rates.csv').open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['n','upper','count','i','j','sign','induced_diamonds',
                         'diamond_role_delta','degree_delta']+
                        ['coeff_'+str(j) for j in range(max_degree+1)])
        for g in graphs:
            n, upper, w = int(g['n']),g['upper'],int(g['count'])
            diamonds, rows = analyse(n,upper)
            unequal = sum(s!=0 for _,_,s,_,_,_ in rows)
            cross[bool(diamonds),bool(unequal)] += w
            total.update(dict(topologies=1,topology_pairs=len(rows),households=w,
                              household_pairs=w*len(rows),unequal_topologies=int(unequal>0),
                              unequal_topology_pairs=unequal,unequal_households=w*(unequal>0),
                              unequal_household_pairs=w*unequal))
            for i,j,s,motif,delta,c in rows:
                writer.writerow([n,upper,w,i,j,s,len(diamonds),motif,delta]+c+
                                [0]*(max_degree+1-len(c)))
                pair_cross[bool(s),bool(motif),s*sign(motif)] += w
                degree_cross[bool(s),bool(delta),s*sign(delta)] += w
            if checks:
                for r in (Q(1,4),Q(1),Q(4)):
                    known = checks[n,upper,r]
                    gaps = [abs(evaluate(row[-1],r,n)) for row in rows]
                    assert (w,len(rows),unequal,max(gaps),sum(gaps)) == (
                        int(known['count']),int(known['pairs']),int(known['unequal']),
                        Q(known['max_abs_gap']),Q(known['sum_abs_gaps']))
    print('All rates r>0. Every numerator is zero or has one strict coefficient sign after zeros are omitted.')
    for k,v in total.items():
        print(k,v)
    print('Households (has induced diamond, has unequal pair):',dict(cross))
    print('Pairs (unequal, nonzero signed diamond role, sign product):',dict(pair_cross))
    print('Pairs (unequal, unequal degrees, sign product):',dict(degree_cross))
    print('Cross-check rows at 1/4, 1, 4:',len(checks))
    # Outside the corpus, induced diamonds are neither necessary nor sufficient.
    for partition in [(2,3),(2,2,2)]:
        labels = [j for j,z in enumerate(partition) for _ in range(z)]
        n = len(labels)
        upper = ''.join(str(int(i!=j)) for i,j in combinations(labels,2))
        diamonds, rows = analyse(n,upper)
        gaps = [evaluate(c,Q(1),n) for i,j,s,m,d,c in rows if s]
        if partition==(2,3):
            assert not diamonds and gaps==[Q(1,288)]*6
        else:
            assert len(diamonds)==12 and not gaps
        print('Outside corpus, complete multipartite graph',partition,
              'diamonds',len(diamonds),'unequal pairs',len(gaps),
              'max gap at r=1',max(map(abs,gaps),default=0))


if __name__=='__main__':
    main()
