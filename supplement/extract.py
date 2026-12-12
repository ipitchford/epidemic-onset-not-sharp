"""Rebuild anonymous graph frequencies from the pinned Goeyvaerts.rda.

Use Python >= 3.9. The script reads a local file and prints a CSV on stdout.
Checks and aggregate statistics go to stderr. No network access is required.
Source: Goeyvaerts et al. (2018), doi:10.1098/rspb.2018.2201. Networks
curated by Pietro Coletti, distributed by P. N. Krivitsky's ergm.multi.
https://github.com/statnet/ergm.multi/blob/3b7f2504732ab5b24052f1d6b84e798de68f8d7f/data/Goeyvaerts.rda
"""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
from struct import unpack
import gzip
import io
import sys

SHA = "8f6d46a34a8963ec79f507d0094c8c54a003b2a4c8a1dd1128a76887acad93c6"


def read_networks(path):
    """Minimal R XDR version 3 reader, exclusively for this checksum."""
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Expected the pinned Goeyvaerts.rda")
    buf = io.BytesIO(gzip.decompress(raw))
    refs = [None]

    def integer():
        return unpack(">i", buf.read(4))[0]

    def value():
        flags = integer()
        kind = flags & 255
        if kind == 254:  # nil
            return None
        if kind == 255:  # reference
            return refs[flags >> 8]
        if kind == 1:  # symbol
            refs.append(value())
            return refs[-1]
        if kind == 2:  # tagged pairlist
            if flags & 512:
                value()
            key = value() if flags & 1024 else "_"
            item = value()
            return {key: item, **(value() or {})}
        size = integer()
        if kind == 9:  # string
            return buf.read(size).decode() if size >= 0 else None
        if kind in (16, 19):  # string or generic vector
            x = [value() for _ in range(size)]
        elif kind in (10, 13, 14):  # logical, integer or real vector
            fmt, width = ("d", 8) if kind == 14 else ("i", 4)
            x = list(unpack(f">{size}{fmt}", buf.read(width * size)))
        else:
            raise ValueError(f"Unexpected R object type {kind}")
        attrs = value() if flags & 512 else {}
        if "names" in attrs:
            assert len(attrs["names"]) == len(x)
            return dict(zip(attrs["names"], x))
        return x

    header = buf.read(7)
    versions = unpack(">iii", buf.read(12))
    encoding = buf.read(integer())
    assert header == b"RDX3\nX\n" and versions[0] == 3 and encoding == b"UTF-8"
    result = value()["Goeyvaerts"]
    assert buf.read() == b""
    return result


def graph(h):
    # All edges in the archived graphs represent physical contacts.
    meta = h["gal"]
    n = len(h["val"])
    assert meta["directed"] == [0] and meta["n"] == [n]
    edges = set()
    for edge in h["mel"]:
        if edge is None:
            continue
        assert edge["atl"]["na"] == [0] and edge["atl"]["touch"] == [1]
        i, j = sorted(v - 1 for v in edge["inl"] + edge["outl"])
        assert 0 <= i < j < n and (i, j) not in edges
        edges.add((i, j))
    return n, frozenset(edges)


@lru_cache(None)
def encode(n, edges):
    # Select the least row-major upper triangle over all vertex permutations.
    def bits(order):
        return "".join("1" if (min(i,j), max(i,j)) in edges else "0"
                       for i,j in combinations(order, 2))
    return min(map(bits, permutations(range(n))))


def diamonds(n, edges):
    return sum(sum(e in edges for e in combinations(four, 2)) == 5
               for four in combinations(range(n), 4))


def main(path):
    networks = read_networks(path)
    counts = Counter()
    day = {0: Counter(), 1: Counter()}
    totals = Counter()
    for h in networks:
        n, edges = graph(h)
        totals["all_people"] += n
        totals["all_edges"] += len(edges)
        if h["gal"]["included"] != [1]:
            assert n in (3,4) and 2*len(edges)==n*(n-1)
            continue
        if n == 4:
            day[h["gal"]["weekday"][0]][len(edges)] += 1
        k = diamonds(n, edges)
        totals["with_diamonds"] += k > 0
        totals["diamond_copies"] += k
        totals["included_people"] += n
        totals["included_edges"] += len(edges)
        counts[n, encode(n, edges)] += 1

    assert len(networks) == 318 and sum(counts.values()) == 316
    assert totals["all_people"] == 1266 and totals["all_edges"] == 1861
    assert totals["included_people"] == 1259
    print("Included networks by size:", file=sys.stderr)
    for n in range(2, 8):
        print(n, sum(c for (m,_),c in counts.items() if m == n), file=sys.stderr)
    for w, label in [(1, "Weekday"), (0, "Weekend")]:
        hist = [day[w][i] for i in range(7)]
        den = sum(hist)
        p = hist[6] / den
        d = sum(i*c for i,c in enumerate(hist)) / (6*den)
        print(f"{label} n=4, 0 to 6 edges: {hist}, complete {p:.7f}, density {d:.7f}",
              file=sys.stderr)
    print(dict(totals), file=sys.stderr)
    print("n,upper,count")
    for (n,bits),c in sorted(counts.items()):
        print(f"{n},{bits},{c}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "Goeyvaerts.rda")
