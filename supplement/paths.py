"""Exact mean final count on network 89 (no calendar limit), bounded at 200.
Run with no arguments using the aggregate polynomial: this writes the exact
enclosures and calendar-loss bounds to network89_exact.csv. With two arguments,
read the pinned RDS and simulation CSV, rebuild the polynomial, extract the 40
archived estimates for network 89 into a local working file (not distributed,
since the replication package states no licence) and also write the derived
comparison network89.csv. No vertex labels or contacts are written.
"""
import sys,csv
from collections import Counter,defaultdict
from itertools import combinations
from fractions import Fraction as Q
from pathlib import Path
from math import prod
from profile_grid import S,matched,failure,show
HERE=Path(__file__).resolve().parent
def build(edges,grid):
    from corpus import data,validate,GRID
    from bisect import bisect_left,bisect_right
    x,y,key,val=data(edges)
    g=defaultdict(set)
    for p in range(bisect_left(key,89),bisect_right(key,89)):
        a,b=x[p],y[p]
        if a!=b:g[a].add(b);g[b].add(a)
    groups=[];unseen=set(g)
    while unseen:
        stack=[unseen.pop()];A=set(stack)
        while stack:
            for j in g[stack.pop()]-A:
                stack.append(j);unseen.remove(j);A.add(j)
        groups.append(A)
    V=max(groups,key=len)
    assert len(V)==60 and sum(len(g[i]) for i in V)==122
    poly=Counter();lengths=Counter();multiplicity=Counter()
    for s in V:
        walks=defaultdict(list)
        def visit(v,prev,arcs):
            if arcs:
                walks[v].append(arcs)
                lengths[len(arcs)]+=1
            for u in g[v]-prev:visit(u,prev|{u},arcs|{(v,u)})
        visit(s,{s},set())
        assert len(walks)==59
        for paths in walks.values():
            multiplicity[len(paths)]+=1
            assert len(paths)<=4
            for j in range(1,len(paths)+1):
                for X in combinations(paths,j):
                    d=Counter(a for a,b in set.union(*X))
                    assert max(d.values())<=2
                    poly[sum(v==1 for v in d.values()),sum(v==2 for v in d.values())]+=(-1)**(j+1)
    assert sum(poly.values())==60*59
    with (HERE/'network89_polynomial.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['power_T','power_m2','signed_terms','simple_paths_of_length_power_T'])
        for i,j in sorted(poly):
            w.writerow([i,j,poly[i,j],lengths[i] if j==0 else 0])
        assert sum(lengths.values())==sum(lengths[i] for i,j in poly if j==0)
    validate(grid,GRID)
    with (HERE/'network89_estimates.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['D','c','observed_mean','paired_sd'])
        rows=[r for r in csv.DictReader(open(grid)) if r['net_num']=='89']
        assert len(rows)==40
        for r in sorted(rows,key=lambda r:(int(r['D']),Q(r['c']))):
            w.writerow([r['D'],r['c'],r['fs_diff_mean'],r['fs_diff_sd']])
    print('Reconstructed ordered pairs by path multiplicity:',dict(sorted(multiplicity.items())),file=sys.stderr)

def law(v,D,poly,lengths):
    m=failure(v,D)
    # m2 = 1 - 2 E(1-P) + E(1-P)^2
    A,B=S-m[1][1],S-m[1][0]
    a,b=S-2*m[1][1]+m[2][0],S-2*m[1][0]+m[2][1]
    lower=upper=0
    power=max(i+j for i,j in poly)
    for (i,j),z in poly.items():
        x=A**i*a**j*z*S**(power-i-j)
        y=B**i*b**j*z*S**(power-i-j)
        lower+=min(x,y);upper+=max(x,y)
    lo=1+Q(lower,60*S**power);hi=1+Q(upper,60*S**power)
    # Outward upper bound on the defective mass at each first-success age.
    alive=S;dist=[]
    for p,q in zip(*v):
        den=S*2*D
        dist.append(-(-alive*q*(2*D-1)//den))
        alive=-(-alive*(S-p)*(D-1)//(D*S))
    # Dynamic convolution counts delays <=200. Keep a separate overflow
    # term so tails never depend on subtracting near-equal quantities.
    bound=0;tail=0;u=[S]+[0]*200
    for k in range(1,max(lengths)+1):
        w=[0]*201;loss=0
        for i,r in enumerate(u):
            if r:
                for j,p in enumerate(dist,1):
                    if i+j<=200:w[i+j]+=r*p
                    else:loss+=r*p
        u=[-(-x//S) for x in w]
        tail+=-(-loss//S)   # previous overflow propagated with probability at most one
        bound+=lengths[k]*tail
    return lo,hi,Q(bound,60*S)
def main():
    if len(sys.argv)>1:build(*sys.argv[1:])
    poly={};lengths=Counter()
    for r in csv.DictReader((HERE/'network89_polynomial.csv').open()):
        i,j=int(r['power_T']),int(r['power_m2'])
        poly[i,j]=int(r['signed_terms'])
        if not j:lengths[i]=int(r['simple_paths_of_length_power_T'])
    assert sum(poly.values())==3540
    print('Simple paths, largest length, terms',sum(lengths.values()),max(lengths),len(poly))
    est=HERE/'network89_estimates.csv'
    if not est.exists():
        worst=0
        with (HERE/'network89_exact.csv').open('w',newline='') as f:
            w=csv.writer(f);w.writerow(['D','c','gap_lower','gap_upper','constant_loss_upper','peaked_loss_upper'])
            for D in range(7,15):
                for i in range(2,7):
                    c=Q(i,20)
                    _,C,F=matched(c,D,199)
                    a,b,x=law(C,D,poly,lengths)
                    d,e,y=law(F,D,poly,lengths)
                    l,u=d-b-y,e-a+x
                    assert (l>0 or u<0)
                    w.writerow([D,'%.2f'%(i/20),show(l),show(u,1),show(x,1,20),show(y,1,20)])
                    worst=max(worst,x,y)
                    if c==Q(3,10) and D>=9:
                        assert u<0
                        print('D',D,'c .30 gap',show(l),show(u,1))
        print('Cells 40 max calendar loss below',show(worst,1,20))
        return
    count=0;opposite=0;worst=0
    with (HERE/'network89.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['D','c','gap_lower','gap_upper','constant_loss_upper','peaked_loss_upper','observed_minus_predicted_in_SE_lower','observed_minus_predicted_in_SE_upper'])
        for r in csv.DictReader((HERE/'network89_estimates.csv').open()):
            D,c=int(r['D']),Q(r['c'])
            _,C,F=matched(c,D,199)
            a,b,x=law(C,D,poly,lengths)
            d,e,y=law(F,D,poly,lengths)
            l,u=d-b-y,e-a+x
            obs=Q(r['observed_mean']);se=Q(r['paired_sd'])/100
            assert (l>0 or u<0)
            diff=(obs-u)/se,(obs-l)/se
            w.writerow([D,r['c'],show(l),show(u,1),show(x,1,20),show(y,1,20),show(diff[0],d=5),show(diff[1],1,5)])
            opposite+=int(l*obs<0)
            worst=max(worst,x,y)
            if c==Q(3,10) and D>=9:
                assert obs>2*se and u<0
                print('D',D,'c .30 observed',r['observed_mean'],'gap',show(l),show(u,1),'paired SE',show(se,1,6))
            count+=1
    print('Cells',count,'opposite signs',opposite,'max calendar loss below',show(worst,1,20))
if __name__=='__main__':main()

