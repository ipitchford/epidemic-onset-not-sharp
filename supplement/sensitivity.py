"""Moment requirements and weighting sensitivity on graph-class counts."""
import csv
from math import comb
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations
from pathlib import Path
folder=Path(__file__).resolve().parent

def orders(n,bits):
    A=[set() for _ in range(n)]
    for (i,j),x in zip(combinations(range(n),2),bits):
        if x=='1':A[i].add(j);A[j].add(i)
    scores=[0]*n
    for i in range(n):
        counts=[]
        todo=set(range(n))-{i}
        while todo:
            seen={todo.pop()}; stack=list(seen)
            while stack:
                v=stack.pop()
                for w in A[v]&todo:
                    seen.add(w);todo.remove(w);stack.append(w)
            counts.append(len(A[i]&seen))
        counts.sort(reverse=True)
        scores=[max(x,sum(counts[:j+1])) for j,x in enumerate(scores)]
    assert scores[-1]==max(map(len,A))
    return scores

def main():
    for k in [1,2,3,-1]:
        hist=Counter()
        for row in csv.DictReader((folder/'graphs.csv').open()):
            o=orders(int(row['n']),row['upper'])
            hist[o[k-1] if k>0 and k<=len(o) else o[-1]]+=int(row['count'])
        print('Order',k,dict(sorted(hist.items())))
    rows=[r for r in csv.DictReader((folder/'asymmetry.csv').open()) if r['rate']=='1']
    tot=Q(0)
    for r in rows:
        tot+=int(r['count'])*Q(r['sum_abs_gaps'])/int(r['pairs'])
    print('Equal-household mean in percentage points at unit rates',float(100*tot/316))
    rows=[r for r in rows if r['upper']!='000111111111111111111']
    k=sum(int(r['pairs'])*int(r['count']) for r in rows)
    tot=sum(int(r['count'])*Q(r['sum_abs_gaps']) for r in rows)
    print('Without extremal network',k,'pairs, mean and maximum in percentage points',float(100*tot/k),float(100*max(Q(r['max_abs_gap']) for r in rows)))

if __name__=='__main__':main()
