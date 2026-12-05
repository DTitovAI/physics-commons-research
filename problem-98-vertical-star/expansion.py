"""Count or write the explicit translated Pauli expansion of the unrestricted certificate."""

import argparse, hashlib, json
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import tube_psd  # noqa: F401 -- locate the previously published coefficient routines.
from overlap_verify import enable, expanded_atoms, physical_record, quantize
from certificate import add, dot, onsite, group, transform
from mixed_cells import endpoints
from freeze_bulk import endpoint


def expansion(spec, rec):
    G = [tuple(map(tuple, g)) for g in spec["groups"]]
    f = len(rec["points"])
    sites = [p for g in G for p in g]
    lookup = {p: 2 * i for i, p in enumerate(sites)}

    def code(w):
        return sum(("XYZ".index(a) + 1) << lookup[(x, y, z)] for x, y, z, a in w)

    proj = [
        [(0, 3)]
        + [(((axis << lookup[g[0]]) | (axis << lookup[g[1]])), 1) for axis in (1, 2, 3)]
        for g in G[:f]
    ]
    edge = [[(0, 1)]] + [
        [
            ((axis << lookup[tuple(u)]) | (axis << lookup[tuple(v)]), 1)
            for u in left
            for v in right
            for axis in (1, 2, 3)
        ]
        for left, right in spec["bonds"]
    ]
    net = Counter()
    for val, e, m, b, k in spec["terms"]:
        net[e, m] += val
        net[b, k] -= val
    mk = {0: [(0, 1)]}
    order = max(m.bit_count() for e, m in net)
    den = spec["denominator"] * 4 ** (1 + order)
    acc = defaultdict(int)
    for (e, m), val in net.items():
        if not val:
            continue
        if m not in mk:
            v = [(0, 1)]
            for i in range(f):
                if m >> i & 1:
                    v = [(a | b, c * d) for a, c in v for b, d in proj[i]]
            mk[m] = v
        scale = (4 ** (1 + order - m.bit_count() - int(e != 0))) * val
        for op, weight in edge[e]:
            for mask, mul in mk[m]:
                acc[op | mask] += scale * weight * mul
    t = F(spec["coupling"])
    r = physical_record(rec, t)
    base = {}
    for w, a in zip(
        quantize(r, t),
        expanded_atoms(r["points"], r["extra"], r["operators"]),
        strict=True,
    ):
        for word, c in a.items():
            add(base, word, w * c)
    for d in G[:f]:
        for word, c in onsite(d).items():
            add(base, word, F(spec["per_dimer_lift"]) * c)
    common = lcm(den, *(v.denominator for v in base.values()))
    v = {k: x * (common // den) for k, x in acc.items() if x}
    for word, c in base.items():
        add(v, code(word), int(c * common))
    return sites, v, common


def write_official(spec, root, target):
    enable()
    rec = json.loads((root / spec["parent"]).read_text())
    assert (
        hashlib.sha256((root / spec["parent"]).read_bytes()).hexdigest()
        == spec["parent_sha256"]
    )
    sites, v, common = expansion(spec, rec)
    freq = Counter(sum(bool(k >> (2 * i) & 3) for i in range(len(sites))) for k in v)
    info = endpoint(spec)
    lower = sum(n * (4 + 11 * order) for order, n in freq.items())
    print(
        "distinct words in one main cell",
        len(v),
        "conservative bytes for one integer word list",
        lower,
        "weights",
        str(freq),
        flush=True,
    )
    if target is None:
        return
    gridweight = F(4, len(group()))
    lam = F(info["rounded_g"]) / F(spec["coupling"])
    gap = F(info["uniform_gap_at_rounded_g"])
    h = F(9, 100)
    d = endpoints((0, 0, 0))
    vert = {}
    for word, w in onsite(d).items():
        add(vert, word, w * ((1 - lam) * F(27, 200) + gap))
    for z in (-1, 1):
        for word, w in dot(d, endpoints((0, 0, z))).items():
            add(vert, word, w * (1 - lam) * h / 2)
    ratio = lam * gridweight / common
    dd = lcm(ratio.denominator, *((gridweight * w).denominator for w in vert.values()))
    mult = int(dd * ratio)
    assert mult > 0
    out = target / "certificate.json"
    target.mkdir(parents=True, exist_ok=True)
    # Every symmetry has the same word count. Encode each actual orbit copy directly without padding.
    from shutil import disk_usage

    if disk_usage(target).free < 64 * lower:
        raise OSError("insufficient temporary disk space for the explicit expansion")

    def row(w, v):
        return b"[" + str(v).encode() + b",[" + b",".join(w) + b"]]"

    def fmt(t):
        x, y, z, a = t
        return f'[{x},{y},{z},"{a}"]'.encode()

    prefix = json.dumps(
        dict(
            claim="ground_state",
            g=list(F(info["rounded_g"]).as_integer_ratio()),
            h=[9, 100],
            denominator=dd,
        ),
        separators=(",", ":"),
    )[:-1].encode()
    ks = list(v)
    terms = [
        [(i, (k >> (2 * i)) & 3) for i in range(len(sites)) if k >> (2 * i) & 3]
        for k in ks
    ]
    with out.open("wb") as stream:
        stream.write(prefix + b',"terms":[')
        first = True
        for copy, s in enumerate(group()):
            image = [transform(p, s) for p in sites]
            org = tuple(min(x) // 2 * 2 for x in zip(*image))
            coords = [tuple(a - b for a, b in zip(p, org)) for p in image]
            strings = [[None] + [fmt((*p, a)) for a in "XYZ"] for p in coords]
            order = sorted(range(len(coords)), key=coords.__getitem__)
            rank = {a: j for j, a in enumerate(order)}
            if not first:
                stream.write(b",")
            first = False
            stream.write(b'{"weight":1,"shift_bits":19,"matrix":[')
            for j, (k, word) in enumerate(zip(ks, terms)):
                if j:
                    stream.write(b",")
                stream.write(
                    row(
                        (
                            strings[i][a]
                            for i, a in sorted(word, key=lambda t: rank[t[0]])
                        ),
                        v[k] * mult,
                    )
                )
            stream.write(b"]}")
            small = []
            for w, value in vert.items():
                translated = sorted((*transform(t[:3], s), t[3]) for t in w)
                small.append(row(map(fmt, translated), int(value * dd * gridweight)))
            stream.write(
                b',{"weight":1,"shift_bits":19,"matrix":[' + b",".join(small) + b"]}"
            )
            if copy % 4 == 3:
                print("encoded translated cells", copy + 1, flush=True)
        stream.write(b"]}\n")
    print("complete bytes", out.stat().st_size, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("spec", type=Path)
    ap.add_argument("--write", type=Path)
    args = ap.parse_args()
    write_official(json.loads(args.spec.read_text()), args.spec.parent, args.write)
