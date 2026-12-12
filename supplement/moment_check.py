"""Direct check of sharpness at every order on the 29 observed topologies.

The two laws differ in exactly one failure moment up to degree h. For U=1-P
uniform, solve for a density perturbation in the polynomial basis by the
inverse Hilbert matrix. Sum of absolute coefficients <=1/2 certifies positivity.
The closed-cut computation uses the failure moments only.
"""
from math import comb,prod
from fractions import Fraction as Q
from itertools import combinations
import csv
from pathlib import Path
from sensitivity import orders
home=Path(__file__).resolve().parent

def moments(h,d):
    # Column d, zero-based, inverse of H_ij=1/(i+j+1), size h+1.
    a=[(-1)**(i+d)*(i+d+1)*comb(h+1+i,h-d)*comb(h+1+d,h-i)*comb(i+d,i)**2 for i in range(h+1)]
    w=Q(1,2*sum(map(abs,a)))
    values=[sum(Q(v,i+j+1) for i,v in enumerate(a)) for j in range(h+1)]
    assert values==[int(j==d) for j in range(h+1)]
    return [Q(1,j+1)+w*v for j,v in enumerate(values)]

def countlaw(n,bits,m):
    N=[set() for _ in range(n)]
    for (i,j),b in zip(combinations(range(n),2),bits):
        if b=='1':
            N[i].add(j);N[j].add(i)
    # Sum exact reached-set probabilities over all possible seeds together.
    V=set(range(n))
    law=[Q(0) for _ in range(n+1)]
    weights={}
    for d in range(1,n+1):
        for W in combinations(V,d):
            S=frozenset(W)
            factors={i:m[len(N[i]-S)] for i in S}
            w=d*prod(factors.values())
            for T,b in weights.items():
                if T<S:w-=b*prod(factors[i] for i in S-T)
            assert w>=0
            weights[S]=w
            law[d]+=w/n
    assert sum(law)==1
    return law

def average_unreached(law,j):
    return sum(p*(len(law)-1-i)**j for i,p in enumerate(law))
def main():
    graphs=list(csv.DictReader((home/'graphs.csv').open()))
    checks=0
    out=[Q(0)]*3
    populations=[0]*2
    with (home/'moment_comparison.csv').open('w',newline='') as f:
        cw=csv.writer(f)
        cw.writerow(['n','upper','count','D1','D2','maximum_degree','mean_site_bond','mean_markov','mean_independent'])
        for g in graphs:
            n,bits,w=int(g['n']),g['upper'],int(g['count'])
            D=orders(n,bits);h=D[-1]
            ref=countlaw(n,bits,[Q(1,j+1) for j in range(h+1)])
            for d in range(1,h+1):
                law=countlaw(n,bits,moments(h,d))
                for j,b in enumerate(D,1):
                    dif=average_unreached(law,j)-average_unreached(ref,j)
                    if d==b:assert dif>0
                    if d>b:assert dif==0
                    checks+=1
            low=countlaw(n,bits,[Q(1,4)+Q(3,4)*Q(1,3)**j for j in range(h+1)])
            high=countlaw(n,bits,[Q(1,2)**j for j in range(h+1)])
            x,y,z=[n-average_unreached(law,1) for law in [low,ref,high]]
            assert x<=y<=z and (x==y)==(D[0]<=2) and (y==z)==(D[0]==1)
            cw.writerow([n,bits,w,D[0],D[1],h,x,y,z])
            for i,value in enumerate([x,y,z]):out[i]+=value*w
            populations[0]+=w*(x==y);populations[1]+=w*(y==z)
    print('Moment contrasts tested, including lower-order changes with no sign requirement:',checks)
    print('Two-moment and one-moment equalities respectively:',populations)
    print('Equally weighted households. Expected count from one uniform seed, including seed.')
    for t,x in zip(['site-bond','Markov','independent'],out):print(t,x/316,float(x/316))
    print('Differences from Markov, persons per household:',float((out[0]-out[1])/316),float((out[2]-out[1])/316))
if __name__=='__main__': main()
