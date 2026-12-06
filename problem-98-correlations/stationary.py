"""Local stationarity constraints for a hypothetical competing ground state.
For a directed triangle F = T_i.s_j, A = [Q_j,F]. For any eigenstate, the
expectation of [A,H] is zero. Only terms meeting the two dimers enter.
"""

from pencil import *
from itertools import product, combinations
from collections import defaultdict, Counter
from mixed_cells import endpoints, apices
from certificate import norm_word, translated
from quadratic import blocks_for
from fusion import shifted
from math import lcm


def comm(a, b):
    """Return [a,b]/i in the real Pauli-coefficient convention."""
    out = {}
    for wa, x in a.items():
        for wb, y in b.items():
            p = {s[:3]: s[3] for s in wa}
            phase = 0
            for s in wb:
                site, axis = s[:3], s[3]
                if site not in p:
                    p[site] = axis
                elif p[site] == axis:
                    del p[site]
                else:
                    old = p[site]
                    phase += 1 if old + axis in ("XY", "YZ", "ZX") else -1
                    p[site] = ({"X", "Y", "Z"} - {axis, old}).pop()
            if phase % 2:
                w = tuple(sorted((*s, q) for s, q in p.items()))
                add(out, w, x * y * (2 if phase % 4 == 1 else -2))
    return out


def minus(p):
    return {w: -v for w, v in p.items()}


def sumlin(parts):
    total = {}
    for weight, poly in parts:
        for w, z in poly.items():
            add(total, w, z * weight)
    return total


def star(i):
    return [
        tuple(x + sg * int(u == j) for u, x in enumerate(i))
        for j in range(3)
        for sg in (-1, 1)
    ]


def triangle(i, j):
    pt = tuple(sorted(set(endpoints(j)) & set(apices(i))))
    if pt:
        assert len(pt) == 1
        return dot(endpoints(i), pt)
    return {}


def links(cells):
    cells = set(cells)
    for i in sorted(cells):
        yield "q", (i,), onsite(endpoints(i))
    pairs = set()
    for i in cells:
        for j in star(i):
            pairs.add(tuple(sorted((i, j))))
    for i, j in sorted(pairs):
        if i[2] != j[2]:
            yield "v", (i, j), dot(endpoints(i), endpoints(j))
        else:
            if triangle(i, j):
                yield "p", (i, j), triangle(i, j)
            else:
                assert triangle(j, i)
                yield "p", (j, i), triangle(j, i)


def anchor():
    a = (0, 0, 0)
    b = (1, 0, 0)
    return a, b, triangle(a, b)


def identities():
    a, b, L = anchor()
    A = comm(onsite(endpoints(b)), L)
    assert L and A
    return [
        (kind, pos, minus(comm(A, E))) for kind, pos, E in links([a, b]) if comm(A, E)
    ]


def vacuum(poly, groups):
    # Map each Pauli word acting on a product of singlets to the
    # tensor-product Pauli basis on one chosen leg of each singlet.
    site = {u: (i, j) for i, group0 in enumerate(groups) for j, u in enumerate(group0)}
    coef = defaultdict(complex)
    for w, v in poly.items():
        left = {}
        right = {}
        external = []
        phase = 0
        for t in w:
            i, j = site[t[:3]]
            if len(groups[i]) == 1:
                external.append((i, t[-1]))
                continue
            if j == 0:
                left[i] = t[-1]
            else:
                right[i] = t[-1]
                phase += 2
        for i, axis in right.items():
            if i not in left:
                left[i] = axis
            elif left[i] == axis:
                del left[i]
            else:
                old = left[i]
                phase += 1 if old + axis in ("XY", "YZ", "ZX") else -1
                left[i] = ({"X", "Y", "Z"} - {axis, old}).pop()
        coef[(tuple(sorted(left.items())), tuple(sorted(external)))] += int(
            v * 4096
        ) * 1j ** (phase % 4)
        assert (v * 4096).denominator == 1
    return all(v == 0 for v in coef.values())


def images(poly, k, check=True):
    groups = k.groups
    supp = {t[:3] for w in poly for t in w}
    sites = {s for g in groups for s in g}
    p0 = min(supp)
    refs = {}
    for sym in group():
        t = transform(p0, sym)
        q = {transform(s, sym) for s in supp}
        for x in sites:
            off = tuple(a - b for a, b in zip(x, t))
            if any(p % 2 for p in off) or any(
                tuple(y + m for y, m in zip(u, off)) not in sites for u in q
            ):
                continue
            part = shifted(poly, sym, off)
            sig = tuple(sorted(part.items()))
            if sig in refs:
                continue
            if check:
                if any(comm(part, onsite(groups[n])) for n in k.passive):
                    continue
                if not vacuum(part, groups):
                    continue
            refs[sig] = part
    return list(refs.values())


def placements(rec, check=True):
    g, k = sc.pencil(rec)
    for j, (name, info, part) in enumerate(identities()):
        lst = images(part, k, check)
        print(j, name, info, len(part), len(lst), flush=True)


if __name__ == "__main__":
    for p in sys.argv[1:]:
        print(p)
        placements(load_json(Path(p)))
