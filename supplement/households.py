"""Exact final reach on the observed household topologies. No external dependencies."""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from math import prod
from pathlib import Path
import csv
root=Path(__file__).resolve().parent

def matrices(N,r):
    n=len(N)
    def blocked(A,B):
        return 1/prod(1+r*len(N[v]&B) for v in A)
    vertices=frozenset(range(n))
    P=[]
    for i in range(n):
        F={}
        for size in range(n):
            for others in combinations(vertices-{i},size):
                S=frozenset(others)|{i}
                F[S]=blocked(S,vertices-S)-sum(a*blocked(S-T,vertices-S) for T,a in F.items() if T<S)
        assert sum(F.values())==1 and min(F.values())>=0
        P.append([sum((a for S,a in F.items() if j in S),Q(0)) for j in range(n)])
    # Vector recursion, independent of the closed-cut recurrence.
    @lru_cache(None)
    def chain(I,S):
        if not I or not S:return tuple(Q(j not in S) for j in range(n))
        V=[(Q(1),chain(I-{i},S)) for i in I]
        for j in S:
            w=r*len(I&N[j])
            if w: V.append((w,chain(I|{j},S-{j})))
        return tuple(sum(w*b[j] for w,b in V)/sum(w for w,_ in V) for j in range(n))
    for i in vertices:
        assert tuple(P[i])==chain(frozenset({i}),vertices-{i})
    return P

def main():
    rows=list(csv.DictReader((root/'graphs.csv').open()))
    assert sum(int(q['count']) for q in rows)==316
    with (root/'asymmetry.csv').open('w',newline='') as f:
        out=csv.writer(f);out.writerow(['rate','n','upper','count','pairs','unequal','max_abs_gap','sum_abs_gaps'])
        for r in [Q(1,4),Q(1),Q(4)]:
            graphs=pairs=asym=0
            maxgap=total=Q(0)
            for row in rows:
                n,code,w=int(row['n']),row['upper'],int(row['count'])
                E=list(combinations(range(n),2))
                assert len(code)==len(E)
                N=[set() for _ in range(n)]
                for (a,b),t in zip(E,code):
                    if t=='1':N[a].add(b);N[b].add(a)
                P=matrices(N,r)
                gaps=[abs(P[a][b]-P[b][a]) for a,b in E]
                z=sum(x>0 for x in gaps)
                graphs+=w*(z>0);pairs+=w*len(E);asym+=w*z
                maxgap=max(maxgap,max(gaps));total+=w*sum(gaps)
                out.writerow([r,n,code,w,len(E),z,max(gaps),sum(gaps)])
            print('r',r,'households',graphs,'pairs',asym,'of',pairs,'max',maxgap,'=',float(maxgap),'mean gap',float(total/pairs))
if __name__=='__main__':main()
