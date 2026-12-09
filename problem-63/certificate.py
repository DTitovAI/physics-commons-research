"""Integer coefficient certificate for column-weighted unrooted bipartite forests.

Run with Python 3.10+ using only its standard library.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
import json

CASES = {
    "same_column": (((0, 1), (1, 2)),),
    "same_terminal": (((0, 1),), ((0, 2),)),
    "disjoint": (((0, 1),), ((1, 2),)),
}


@lru_cache(None)
def moves(m, part):
    """(selected neighbours, degree, new component partition) for one star."""
    result = []
    for mask in range(1 << m):
        joined = [block for block in part if block & mask]
        degree = mask.bit_count()
        if degree != len(joined):
            continue
        nxt = part
        if degree >= 2:
            nxt = tuple(sorted([b for b in part if not b & mask] + [sum(joined)]))
        result.append((mask, degree, nxt))
    return result


@lru_cache(None)
def side(m, part, marks):
    current = Counter({(part, 0, ()): 1})
    for labels in marks:
        nxt = Counter()
        for (p, flag, powers), count in current.items():
            for mask, degree, target in moves(m, p):
                present = [bit for site, bit in labels if mask & (1 << site)]
                nxt[target, flag | sum(present), powers + (degree-len(present),)] += count
        current = nxt
    counts = [Counter() for _ in range(4)]
    for (p, flag, powers), count in current.items():
        counts[flag][powers] += count
    return counts


@lru_cache(None)
def signed_tail(m, left, right, marks):
    a, b = side(m, left, marks), side(m, right, marks)
    out = Counter()
    for i, j, sign in ((1, 2, 1), (0, 3, -1)):
        for e, x in a[i].items():
            for f, y in b[j].items():
                powers = tuple(v + w for v, w in zip(e, f))
                out[powers] += sign * x * y
    return {powers: v for powers, v in out.items() if v}


@lru_cache(None)
def active_moves(m, left, right):
    choices = defaultdict(Counter)
    for _, a, u in moves(m, left):
        for _, b, v in moves(m, right):
            if max(a, b) >= 2:
                choices[a + b][u, v] += 1
    return choices


def certificate(m):
    initial = tuple(1 << i for i in range(m))
    rows = {name: {} for name in CASES}
    def visit(degrees, pair_counts):
        for name, marks in CASES.items():
            entries = Counter()
            for (p, q), n in pair_counts.items():
                for monomial, value in signed_tail(m, p, q, marks).items():
                    entries[monomial] += n * value
            rows[name].update({(degrees, key): v for key, v in entries.items() if v})
        if len(degrees) == 2*(m - 1):
            return
        children = defaultdict(Counter)
        lower = degrees[-1] if degrees else 2
        for (p, q), count in pair_counts.items():
            for deg, transitions in active_moves(m, p, q).items():
                if deg >= lower:
                    for pair, ways in transitions.items():
                        children[deg][pair] += count * ways
        for deg, child in children.items():
            visit(degrees + (deg,), child)
    visit((), {(initial, initial): 1})
    return rows


def report(m):
    output = {}
    for name, rows in certificate(m).items():
        ordered = [[list(d), list(p), v] for (d, p), v in sorted(rows.items())]
        strict = next(([list(d), list(p), v] for (d, p), v in sorted(rows.items())
                       if len(d) == (name == "same_column") and v > 0), None)
        negative = [x for x in ordered if x[-1] < 0]
        output[name] = dict(nonzero=len(rows), negative=len(negative),
                            minimum=min(rows.values()), first_negative=negative[:1],
                            strictness_witness=strict,
                            sha256=sha256(json.dumps(ordered, separators=(',', ':')).encode()).hexdigest())
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m", type=int, nargs="?", default=4)
    arg = parser.parse_args()
    print(json.dumps(report(arg.m), indent=2))
