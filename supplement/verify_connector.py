"""Exact certificate for the seven-vertex SIR connector. Python 3.9+, no dependencies.

An open directed contact occurs before recovery. Each infected host transmits
on each outgoing arc at rate r and recovers at rate 1. Different hosts use
independent clocks. Verify the terminal reach probabilities in two ways and
verify a rational identity in r by polynomial interpolation.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import prod


EDGES = ((0, 4), (0, 5), (0, 6), (1, 3), (1, 4), (1, 5), (1, 6),
         (2, 3), (2, 4), (2, 5), (2, 6), (3, 5), (4, 6))
V = frozenset(range(7))
N = tuple(frozenset(v for e in EDGES if u in e for v in e if u != v)
          for u in range(7))


def subsets(vertices):
    for size in range(len(vertices) + 1):
        yield from map(frozenset, combinations(sorted(vertices), size))


def cuts(source, target, r):
    """Partition the event of no arc from W to V-W by the exact reached set."""
    def closed(A, B):
        return Q(1) / prod(1 + r * len(N[v] & B) for v in A)

    @lru_cache(None)
    def exactly(W):
        value = closed(W, V - W)
        for T in subsets(W - {source}):
            S = T | {source}
            if S != W:
                value -= exactly(S) * closed(W - S, V - W)
        return value

    return 1 - sum(exactly(T | {source}) for T in subsets(V - {source, target}))


def continuous_time(source, target, r):
    """Independent calculation by first-event conditioning on the SIR chain."""
    @lru_cache(None)
    def hit(I, S):
        if target not in S:
            return Q(1)
        if not I:
            return Q(0)
        force = {v: r * len(N[v] & I) for v in S}
        value = sum(hit(I - {u}, S) for u in I)
        value += sum(f * hit(I | {v}, S - {v}) for v, f in force.items() if f)
        return value / (len(I) + sum(force.values()))

    return hit(frozenset({source}), V - {source})


def gap(r):
    return (8 * r**8 * (3*r**2 + 3*r + 1)
            / ((r+1)**6 * (2*r+1)**4 * (3*r+1)**3))


def main():
    assert list(map(len, N)) == [3, 4, 4, 3, 4, 4, 4]
    for source, target, expected in ((0, 3, Q(3721, 6912)), (3, 0, Q(22319, 41472))):
        assert cuts(source, target, Q(1)) == expected
        assert continuous_time(source, target, Q(1)) == expected
        print(f'{source} -> {target} at unit rates: {expected}')
    # Every expanded term arises from disjoint sets of at most 6 vertices in
    # total, because the target is excluded. Each contributes one factor
    # 1/(1+dr), d in {0,1,2,3,4}. Multiplication by the common denominator
    # product_{d=1}^4 (1+dr)^6 makes both the gap and the difference of cuts
    # polynomials of degree at most 24. Thus 25 distinct checks suffice.
    for i in range(1, 26):
        r = Q(i, 5)
        assert cuts(0, 3, r) - cuts(3, 0, r) == gap(r)
    print('Forward minus reverse at unit rates:', gap(Q(1)))
    print('Verified the gap identity at 25 rational rates (degree bound 24).')


if __name__ == '__main__':
    main()
