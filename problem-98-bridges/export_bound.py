"""Write the full explicit Pauli input after subtracting certified passive-triplet shares."""

from pathlib import Path
from fractions import Fraction as F
import sys, argparse, json
from review import ROOT, read, audit, overlap_verify
from surplus import SHARES, implications
import expansion, star
from collections import Counter
from math import lcm
from certificate import group, transform
from mixed_cells import endpoints
from certificate import onsite, add

base_expansion = expansion.expansion


def adjusted(spec, rec):
    sites, poly, den = base_expansion(spec, rec)
    groups = tuple(tuple(tuple(p) for p in s) for s in spec["groups"])
    cell = overlap_verify.local_base(rec, groups)
    assert cell.passive == [1, 4, 7]
    lookup = {p: 2 * i for i, p in enumerate(sites)}
    for idx, share in zip(cell.passive, SHARES["bulk"], strict=True):
        for word, c in onsite(groups[idx]).items():
            key = sum(("XYZ".index(a) + 1) << lookup[x, y, z] for x, y, z, a in word)
            gain = F(share, 10**7) * c * den
            assert gain.denominator == 1
            add(poly, key, -int(gain))
    return sites, poly, den


def write(spec_path, target):
    assert __debug__ and spec_path.resolve() == (ROOT / "bulk" / "bulk.json").resolve()
    archive = {n: read(ROOT / n / "proof.json") for n in SHARES}
    for n in SHARES:
        audit(ROOT / n, archive[n])
    z = implications(archive)
    assert F(z["rounded_g"]) == F(615710, 10**6)
    info = dict(rounded_g=z["rounded_g"], uniform_gap_at_rounded_g=z["gap"])
    spec = read(spec_path)
    rec = read(spec_path.parent / spec["parent"])
    expansion.enable()
    sites, v, common = adjusted(spec, rec)
    gap = F(z["gap"])
    t = F(spec["coupling"])
    g = F(z["rounded_g"])
    q = star.Q
    lam = (g - q) / (t - q)
    gridweight = F(4, len(group()))
    assert 0 < lam < 1 and gap == (1 - lam) * (1 - 4 * q) - lam * F(z["reduced_loss"])
    star.polynomial()
    assert star.orbit() == 109
    vert = {w: (1 - lam) * q * c for w, c in star.cell().items()}
    for w, c in onsite(endpoints((0, 0, 0))).items():
        add(vert, w, gap * c)
    freq = Counter(sum(bool(k >> (2 * i) & 3) for i in range(len(sites))) for k in v)
    lower = sum(n * (4 + 11 * order) for order, n in freq.items())
    print(info, len(v), flush=True)
    if target is None:
        return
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
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("spec", type=Path)
    ap.add_argument("--write", type=Path)
    a = ap.parse_args()
    write(a.spec, a.write)
