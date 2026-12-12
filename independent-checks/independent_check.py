"""Independent exact checks (written separately from the bundle's scripts).

Method: exact exploration recursion. Reached vertices are explored one at a
time. When vertex v is explored, only its arcs to currently unreached
neighbours matter; we branch on which of them are open, with exact weight
phi(a, b) = E[P^a (1-P)^b] (a opened, b closed), marginalising all other arcs.
Each vertex is explored at most once, so the weights multiply exactly.
This is a different algorithm from the closed-cut recursion used in the
manuscript and from the bundle's arc enumeration.

Laws for the per-vertex transmissibility P:
  exponential(r): P = 1 - exp(-r E), E ~ Exp(1): E[(1-P)^j] = 1/(1+j r)
  bond(T):        P = T almost surely
  sitebond(a,b):  P = b with probability a, else 0
Python 3.10+, standard library only.

  python3 -B independent_check.py --selfcheck graphs.csv
      re-derives the connector values, root brackets, diamond and toast values,
      the household means and the two-moment bracket on all 29 topologies.
  python3 -B independent_check.py --graph edges.csv --T 0.5 --m2 0.3333 [--rate 1]
      exact two-moment bracket (Corollary 11 of the manuscript) for the mean number
      ever infected from one uniform seed, on a small graph (at most 12 people).
      edges.csv has header source,target; a blank target declares an isolated vertex.
      With --rate r, also the exact mean in the homogeneous exponential model
      (contact rate r, recovery rate 1), whose T and E[P^2] are then used.
"""
import sys, csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, sqrt


def law_exponential(r):
    r = F(r)
    def phi(a, b):
        return sum(comb(a, i) * (-1) ** i / (1 + (b + i) * r) for i in range(a + 1))
    return phi


def law_bond(T):
    T = F(T)
    return lambda a, b: T ** a * (1 - T) ** b


def law_sitebond(a0, b0):
    a0, b0 = F(a0), F(b0)
    def phi(a, b):
        if a == 0:
            return (1 - a0) + a0 * (1 - b0) ** b
        return a0 * b0 ** a * (1 - b0) ** b
    return phi


def reached_law(adj, seed, phi):
    """Exact law of the final reached set from one seed: dict frozenset->prob."""
    n = len(adj)
    out = {}

    def rec(reached, todo, w):
        if not todo:
            out[reached] = out.get(reached, 0) + w
            return
        v = min(todo)
        rest = todo - {v}
        cand = [u for u in adj[v] if u not in reached]
        d = len(cand)
        for k in range(d + 1):
            for sub in combinations(cand, k):
                s = frozenset(sub)
                rec(reached | s, rest | s, w * phi(k, d - k))

    rec(frozenset([seed]), frozenset([seed]), F(1))
    return out


def reach_prob(adj, x, y, phi):
    return sum(p for S, p in reached_law(adj, x, phi).items() if y in S)


def mean_final(adj, phi):
    n = len(adj)
    tot = F(0)
    for s in range(n):
        tot += sum(p * len(S) for S, p in reached_law(adj, s, phi).items())
    return tot / n


def decode(n, upper):
    adj = {i: set() for i in range(n)}
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            if upper[k] == '1':
                adj[i].add(j); adj[j].add(i)
            k += 1
    return adj


def connector():
    adj = {i: set(range(7)) - {i} for i in range(7)}
    rm = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 6), (6, 3), (0, 3)]
    for a, b in rm:
        adj[a].discard(b); adj[b].discard(a)
    return adj


def main(graphs_csv):
    ok = True
    def check(name, cond):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + name)
        ok &= bool(cond)

    one = law_exponential(1)
    # diamond (two triangles sharing an edge): edges st, sa, at, au, ut
    s, t, a, u = range(4)
    dia = {s: {t, a}, t: {s, a, u}, a: {s, t, u}, u: {a, t}}
    check("diamond t->s = 29/48", reach_prob(dia, t, s, one) == F(29, 48))
    check("diamond s->t = 43/72", reach_prob(dia, s, t, one) == F(43, 72))
    m = [F(1, i + 1) for i in range(4)]  # uniform moments m_0..m_3
    check("diamond gap = m1(m1 m3 - m2^2)",
          reach_prob(dia, t, s, one) - reach_prob(dia, s, t, one) == m[1] * (m[1] * m[3] - m[2] ** 2))
    tot_s = sum(p * len(S) for S, p in reached_law(dia, s, one).items())
    tot_a = sum(p * len(S) for S, p in reached_law(dia, a, one).items())
    check("toast means 95/36 (deg-2 seed), 137/48 (deg-3 seed)", (tot_s, tot_a) == (F(95, 36), F(137, 48)))

    C = connector()
    check("connector degrees", [len(C[i]) for i in range(7)] == [3, 4, 4, 3, 4, 4, 4])
    hp, hm = reach_prob(C, 0, 3, one), reach_prob(C, 3, 0, one)
    check("connector h+(1)=22326/41472, h-(1)=22319/41472", (hp, hm) == (F(22326, 41472), F(22319, 41472)))
    b = 2 / (F(1, 2) * hp + F(1, 2) * hm)
    check("b = 165888/44645", b == F(165888, 44645))
    check("b c+(1), b c-(1)", (b * hp / 2, b * hm / 2) == (F(44652, 44645), F(44638, 44645)))

    def g(r, h):  # b * p(r) * h(r) - 1
        ph = law_exponential(r)
        p = F(r) / (1 + F(r))
        return b * p * h(C, ph) - 1
    hpf = lambda G, ph: reach_prob(G, 0, 3, ph)
    hmf = lambda G, ph: reach_prob(G, 3, 0, ph)
    check("r_L in (0.99987, 0.99988)", g(F(99987, 100000), hpf) < 0 < g(F(99988, 100000), hpf))
    check("r_R in (1.00012, 1.00013)", g(F(100012, 100000), hmf) < 0 < g(F(100013, 100000), hmf))
    # gap identity at a few rational rates
    good = True
    for r in [F(1, 3), F(2), F(7, 5)]:
        ph = law_exponential(r)
        lhs = reach_prob(C, 0, 3, ph) - reach_prob(C, 3, 0, ph)
        rhs = 8 * r ** 8 * (3 * r * r + 3 * r + 1) / ((1 + r) ** 6 * (1 + 2 * r) ** 4 * (1 + 3 * r) ** 3)
        good &= lhs == rhs
    check("connector gap identity at r=1/3, 2, 7/5", good)

    # tree constants at r=1 (closed forms)
    uu = (sqrt(5) - 1) / 2; z = sqrt(2) - 1; p = 0.5
    B = lambda j: 1 - uu ** j
    A = lambda j: 1 - (1 - z ** (j + 1)) / ((j + 1) * (1 - z))
    G = 1 - (1 - B(3) * p * A(3)) ** 2
    print(f"   B4={B(4):.6f} A4={A(4):.6f} G={G:.6f} manyseed mean={B(4)/2*G:.6f} oneseed mean={A(4)*B(4)*G/4:.6f}")
    check("r=1 constants", abs(B(4) - 0.854102) < 1e-6 and abs(G - 0.397437) < 1e-6
          and abs(B(4) / 2 * G - 0.169726) < 1e-6 and abs(A(4) * B(4) * G / 4 - 0.056242) < 1e-6)

    # households: exponential r=1, bond T=1/2, two-moment site-bond a=3/4, b=2/3
    rows = list(csv.DictReader(open(graphs_csv)))
    W = sum(int(rw['count']) for rw in rows)
    res = {}
    for name, law in [("exp", one), ("bond", law_bond(F(1, 2))), ("sb", law_sitebond(F(3, 4), F(2, 3)))]:
        res[name] = sum(int(rw['count']) * mean_final(decode(int(rw['n']), rw['upper']), law) for rw in rows) / W
    print("   households: " + ", ".join(f"{k}={float(v):.5f}" for k, v in res.items()), "weight", W)
    check("household means 2.87504 / 3.12647 / 2.82921",
          [round(float(res[k]), 5) for k in ("exp", "bond", "sb")] == [2.87504, 3.12647, 2.82921])
    # bracket corollary on every topology: sb <= exp <= bond, with equality pattern
    br = True
    for rw in rows:
        adj = decode(int(rw['n']), rw['upper'])
        e, bo, sb = (mean_final(adj, l) for l in (one, law_bond(F(1, 2)), law_sitebond(F(3, 4), F(2, 3))))
        br &= sb <= e <= bo
    check("bracket sb <= exp <= bond on all 29 topologies", br)
    print("ALL PASS" if ok else "SOME FAILED")
    return 0 if ok else 1


def read_edges(path):
    names = {}
    adj = {}
    def idx(x):
        if x not in names:
            names[x] = len(names); adj[names[x]] = set()
        return names[x]
    with open(path, newline='', encoding='utf-8') as f:
        rd = csv.DictReader(f)
        if rd.fieldnames is None or [h.strip() for h in rd.fieldnames[:2]] != ['source', 'target']:
            raise ValueError('header must be source,target')
        for row in rd:
            a = (row['source'] or '').strip(); b = (row['target'] or '').strip()
            if not a:
                raise ValueError('empty source label')
            i = idx(a)
            if b:
                j = idx(b)
                if i == j or j in adj[i]:
                    raise ValueError('self-loop or duplicate edge: %s,%s' % (a, b))
                adj[i].add(j); adj[j].add(i)
    if len(adj) > 12:
        raise ValueError('exact enumeration is limited to 12 people')
    return adj


def bracket_cli(args):
    import json
    adj = read_edges(args.graph)
    out = {'people': len(adj), 'edges': sum(map(len, adj.values())) // 2}
    if args.rate is not None:
        r = F(args.rate)
        T = r / (1 + r); m2 = 1 - F(2) / (1 + r) + F(1) / (1 + 2 * r)
        out['exponential_mean'] = float(mean_final(adj, law_exponential(r)))
    else:
        T, m2 = F(args.T), F(args.m2)
    if not (0 < T <= 1 and T * T <= m2 <= T):
        raise ValueError('need 0 < T <= 1 and T^2 <= m2 <= T')
    out['T'] = float(T); out['m2'] = float(m2)
    out['lower_site_bond'] = float(mean_final(adj, law_sitebond(T * T / m2, m2 / T)))
    out['upper_bond'] = float(mean_final(adj, law_bond(T)))
    out['note'] = ('Mean number ever infected from one uniform seed, including the seed; '
                   'static unweighted contacts, common transmissibility law, no calendar limit.')
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--selfcheck', metavar='GRAPHS_CSV')
    ap.add_argument('--graph', metavar='EDGES_CSV')
    ap.add_argument('--T', default=None)
    ap.add_argument('--m2', default=None)
    ap.add_argument('--rate', default=None)
    a = ap.parse_args()
    if a.selfcheck:
        sys.exit(main(a.selfcheck))
    if a.graph and (a.rate is not None or (a.T is not None and a.m2 is not None)):
        sys.exit(bracket_cli(a))
    ap.print_help(); sys.exit(2)
