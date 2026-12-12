"""Independent exact queue checks. Run with Python 3.10+.

The queue recursion uses no code or output of the manuscript's cut recursion.
The only file input, graphs.csv, is used for the separate household tally.
"""
from itertools import combinations, permutations
from collections import Counter
from functools import cache
from math import comb
from pathlib import Path
import csv

if not __debug__:
    raise RuntimeError("Assertions are required. Run Python without -O or -OO.")


@cache
def wt(d, j, k):
    """Integer mass of one specified j-subset of d targets, scaled by b.

    For k=0, use the baseline law. Otherwise perturb its first k+1 masses
    with alternating binomial coefficients. Each law has denominator 40
    and places its masses at i/4, for i=0,...,4.
    """
    return sum((8 + ((-1)**i * comb(k, i) if k and i <= k else 0))
               * i**j * (4-i)**(d-j) * 4**(4-d) for i in range(5))


b = 40 * 4**4


def run(n, N, k):
    """Return four moments of the unreached count, scaled by n*b**n.

    q holds reached but unprocessed vertices, s the unreached ones.
    One vertex leaves q at each step and never returns. If q becomes
    empty, all remaining s vertices contribute dummy factors of b.
    Summing across the n choices of a single seed avoids division by n.
    """
    @cache
    def check(q, s):
        if not q:
            return tuple((s.bit_count()**j) * b**s.bit_count()
                         for j in range(1, 5))
        v = q & (-q)
        u = q ^ v
        avail = N[v.bit_length()-1] & s
        d = avail.bit_count()
        a = avail
        out = [0]*4
        while True:
            results = check(u | a, s ^ a)
            w = wt(d, a.bit_count(), k)
            for i, z in enumerate(results):
                out[i] += z*w
            if not a:
                break
            a = (a-1) & avail
        return out

    return tuple(map(sum, zip(*(check(1 << i, (2**n-1) ^ (1 << i))
                                for i in range(n)))))


def orders(n, N):
    """Compute D_1 through D_4 by deleting each possible transmitting vertex."""
    o = [0]*4
    for root in range(n):
        comp = []
        unseen = (2**n-1) ^ (1 << root)
        while unseen:
            W = unseen & -unseen
            while True:
                X = W
                for i in range(n):
                    if X & (1 << i):
                        W |= N[i] & unseen
                if W == X:
                    break
            comp.append((W & N[root]).bit_count())
            unseen ^= W
        for j in range(1, 5):
            o[j-1] = max(o[j-1], sum(sorted(comp, reverse=True)[:j]))
    return o


def graph(n, s):
    """Read the strict upper triangle in row-major order."""
    N = [0]*n
    for u, (i, j) in zip(s, combinations(range(n), 2)):
        if u == '1':
            N[i] |= 1 << j
            N[j] |= 1 << i
    return N


def main():
    tot = Counter()
    for n in range(1, 6):
        for m in range(1 << comb(n, 2)):
            N = graph(n, f'{m:0{comb(n,2)}b}')
            o = orders(n, N)
            R = run(n, N, 0)
            for k in range(1, n):
                Z = run(n, N, k)
                for j, d in enumerate(o):
                    if d > k:
                        continue
                    tot['equal' if d < k else 'strict'] += 1
                    assert ((Z[j] == R[j]) if d < k else (Z[j] > R[j])), (
                        n, m, k, j+1, d, R[j], Z[j])
            # Enumerate each undirected cycle once, fixing start and direction.
            E = Counter()
            for l in range(3, n+1):
                for a in permutations(range(n), l):
                    if a[0] != min(a) or a[1] > a[-1]:
                        continue
                    cyc = list(zip(a, a[1:]+a[:1]))
                    if all(N[i] & (1 << j) for i, j in cyc):
                        E.update(tuple(sorted(e)) for e in cyc)
            assert (o[0] <= 2) == (max(E.values(), default=0) <= 1), (n, m)
            assert (o[0] <= 1) == (not E), (n, m)
            tot['graphs'] += 1
    print(tot)
    hh = Counter()
    with Path(__file__).with_name('graphs.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            n = int(row['n'])
            hh[orders(n, graph(n, row['upper']))[0]] += int(row['count'])
    print(hh)
    # Regression checks against the first in-memory run reported in the addendum.
    assert tot == Counter(equal=5365, strict=4376, graphs=1099)
    assert hh == Counter({1:29, 2:72, 3:149, 4:55, 5:9, 6:2})


if __name__ == '__main__':
    main()
