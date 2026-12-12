"""Enumerate every open-arc set of a diamond under Markov SIR.

Rates of contacts and recoveries are equal. Every tail vertex receives
an independent U[0,1] random transmissibility. Given all these variables,
all directed arcs are independent. A specific subset of j out of d arcs
has integrated probability 1 / ((d+1) binom(d,j)).
"""
from math import comb, prod
from fractions import Fraction as F
from itertools import product


def enumerate_arc_sets():
    adjacency = {'s':'ta', 't':'sau', 'a':'stu', 'u':'at'}
    def choices(neighbours):
        d=len(neighbours)
        for mask in range(2**d):
            targets = {v for i,v in enumerate(neighbours) if mask & (1<<i)}
            yield targets,F(1,(d+1)*comb(d,len(targets)))
    for state in product(*(choices(adj) for adj in adjacency.values())):
        arcs = {v:entry[0] for v,entry in zip(adjacency,state)}
        yield arcs,prod(entry[1] for entry in state)


def reach(arcs,src,dst):
    reached = {src}
    while True:
        new = reached.union(*(arcs[v] for v in reached))
        if new==reached:
            return dst in new
        reached = new


def check():
    masses = {(i,j):F(0) for i,j in product([False,True],repeat=2)}
    counts = dict.fromkeys("st", F(0))
    for arcs,prob in enumerate_arc_sets():
        for x in counts:
            counts[x]+=prob*sum(reach(arcs,x,y) for y in arcs)
        masses[reach(arcs,'s','t'),reach(arcs,'t','s')] += prob
    forward = masses[1,1]+masses[1,0]
    reverse = masses[1,1]+masses[0,1]
    assert sum(masses.values()) == 1
    assert (forward,reverse) == (F(43,72), F(29,48))
    assert counts == {"s":F(95,36), "t":F(137,48)}
    print("Expected final counts",counts)
    print('s to t:',forward,'t to s:',reverse,'gap:',reverse-forward)
    for (st,ts),prob in masses.items():
        print('s to t',st,'t to s',ts,'probability',prob)


if __name__ == '__main__':
    check()
