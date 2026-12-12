"""Moment requirements and a sign test for a static simple undirected graph.

Run 'python3 network_test.py --help'. The signs use the matched 199-age
protocol of Burchard et al. (2026) with no calendar deadline and one
uniform seed. They are theoretical signs, not predictions of observed cases.
"""
import argparse, csv, json
from itertools import combinations
from pathlib import Path
from fractions import Fraction
HOME=Path(__file__).resolve().parent

def requirements(adj):
    """D_j by one iterative depth-first search. O(n+m log(max(2,Delta)))."""
    if not adj:raise ValueError('Graph must contain a vertex')
    for v,group in adj.items():
        if v in group or any(v not in adj[x] for x in group):
            raise ValueError('Expected a simple undirected graph')
    disc={};low={};back={};pieces={v:[] for v in adj}
    for root in adj:
        if root in disc:continue
        disc[root]=low[root]=len(disc);back[root]=0
        stack=[(root,root,iter(adj[root]),0)]
        while stack:
            v,parent,it,start=stack[-1]
            try:w=next(it)
            except StopIteration:
                stack.pop()
                if v!=parent:
                    if low[v]>=disc[parent]:
                        pieces[parent].append(1+back[parent]-start)
                    low[parent]=min(low[parent],low[v])
                continue
            if w==parent:continue
            if w not in disc:
                disc[w]=low[w]=len(disc);back[w]=0
                stack.append((w,v,iter(adj[w]),back[v]))
            elif disc[w]<disc[v]:
                back[w]+=1
                low[v]=min(low[v],disc[w])
    # Each separated DFS child contributes one tree edge and the number
    # of back edges to v encountered during that child's traversal.
    # All other neighbours are in a single component on the parent's side.
    delta=max(map(len,adj.values()))
    result=[0]*max(1,delta)
    for v,counts in pieces.items():
        remainder=len(adj[v])-sum(counts)
        if remainder<0:raise AssertionError('Negative remainder')
        if remainder:counts.append(remainder)
        total=0
        for i,count in enumerate(sorted(counts,reverse=True)):
            total+=count
            result[i]=max(result[i],total)
    for i in range(1,len(result)):result[i]=max(result[i],result[i-1])
    if result[-1]!=delta:raise AssertionError('Inconsistent degree')
    while len(result)>1 and result[-2]==delta:result.pop()
    return result

def from_csv(path):
    adj={}
    with open(path,encoding='utf-8-sig',newline='') as f:
        rows=csv.reader(f)
        if next(rows,[])!=['source','target']:raise ValueError('Header must be source,target')
        for row in rows:
            if len(row)!=2 or not row[0].strip():raise ValueError('Expected source,target on each row')
            a,b=map(str.strip,row)
            adj.setdefault(a,set())
            if b:
                if a==b or b in adj[a]:raise ValueError('Loop or duplicate undirected edge')
                adj[a].add(b);adj.setdefault(b,set()).add(a)
    return adj

def from_bits(n,bits):
    adj={i:set() for i in range(n)}
    assert len(bits)==n*(n-1)//2
    for (i,j),x in zip(combinations(range(n),2),bits):
        if x=='1':adj[i].add(j);adj[j].add(i)
    return adj
def classify(d,through):
    if d<2:return 'equal'
    if through==1:return 'lower'
    if d<=through:return 'higher'
    return 'unresolved'
def report(adj):
    d=requirements(adj)
    by_sign={}
    with (HOME/'corpus.csv').open() as f:
        for row in csv.DictReader(f):
            sign=classify(d[0],int(row['positive_through']))
            by_sign.setdefault(sign,[]).append((int(row['D']),str(Fraction(row['c']))))
    return dict(vertices=len(adj),edges=sum(map(len,adj.values()))//2,
                D_by_order_starting_at_1_then_constant=d,
                moments_for_mean=d[0],moments_for_law=d[-1],
                peaked_minus_constant_mean_by_D_and_c_no_calendar_limit=by_sign)
def selftest():
    from sensitivity import orders
    t=0
    for n in range(1,6):
        m=n*(n-1)//2
        for mask in range(1<<m):
            bits=format(mask,'0'+str(m)+'b') if m else ''
            ref=orders(n,bits); got=requirements(from_bits(n,bits))
            assert ref==got+[got[-1]]*(len(ref)-len(got))
            t+=1
    with (HOME/'graphs.csv').open() as f:
        for r in csv.DictReader(f):
            n=int(r['n']);bits=r['upper']
            ref=orders(n,bits);got=requirements(from_bits(n,bits))
            assert ref==got+[got[-1]]*(len(ref)-len(got))
    with (HOME/'topology_counts.csv').open() as f:
        hist=[(int(r['D1']),int(r['multiplicity'])) for r in csv.DictReader(f)]
    with (HOME/'corpus.csv').open() as f:
        rows=list(csv.DictReader(f))
        for r in rows:
            for name,label in [('lower','negative'),('higher','positive'),('equal','equal'),('unresolved','undecided')]:
                assert sum(w for k,w in hist if classify(k,int(r['positive_through']))==name)==int(r[label])
        assert len(rows)==40 and sum(int(r['negative'])+int(r['positive']) for r in rows)==55878
    print('All',t,'labelled small graphs and 29 household types match vertex deletion.')
    print('All 40 corpus sign totals reproduced from the topology histogram.')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--graph',help='CSV header source,target. Use blank target for an isolated vertex.')
    group.add_argument('--household',type=int,choices=range(1,30),help='Row in graphs.csv counting data rows from 1')
    group.add_argument('--selftest',action='store_true')
    args=parser.parse_args()
    if args.selftest:selftest()
    else:
        if args.graph:adj=from_csv(args.graph)
        else:
            with (HOME/'graphs.csv').open() as f:r=list(csv.DictReader(f))[args.household-1]
            adj=from_bits(int(r['n']),r['upper'])
        print(json.dumps(report(adj),indent=2))

