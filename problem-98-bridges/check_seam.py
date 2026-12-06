"""Replay the two-layer obstruction, including the signed spin-dependent corrections."""

from pathlib import Path
from fractions import Fraction as F
from central import center, triple
from through import fourth
from wider import prepare, SECOND
from fusion import IDENTITY
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "problem-98-correlations"))
from marked_seam import (
    obtain,
    mark,
    row_spin,
    LOW,
    HIGH,
    FACES,
    EXTRA,
    pairs,
    Patch,
    HERE,
    load_json,
)
import seam_proof
from pencil import jsonload, jwrite, onsite, group, add
from certificate import translated, norm_word
from quadratic import jordan
from projection import project, MIRROR
import numpy as np


def contraction(p, poly):
    # One end always lies on the omitted arm. The operation vanishes on that projection.
    frozen = {s: i for i, pair in enumerate(p) if i not in SECOND for s in pair}
    assert not project(poly, IDENTITY, frozen)
    # It also vanishes when projecting onto the other layer alone.
    source = {z for w in poly for x, y, z, axis in w}
    assert len(source) == 1
    dropped = {s: i for i, pair in enumerate(p) if pair[0][2] in source for s in pair}
    assert not project(poly, IDENTITY, dropped)


def orbit_check():
    p = Patch(load_json(HERE / "bulk" / "bulk.json")).pairs
    for a, b in FACES + EXTRA:
        for k in range(4):
            out = {}
            for sign, idx, ends in [(1, a, (2, 10)), (-1, b, (0, 7))]:
                word = pairs(p, *ends)[k]
                for s in sorted(set(idx) - set(ends)):
                    word = jordan(word, onsite(p[s]))
                rev = project(word, MIRROR, {})
                for src in [word, rev]:
                    contraction(p, src)
                    for t in group():
                        for w, v in translated(src, t):
                            add(out, norm_word(w), sign * v)
            assert not out, (a, b, k)


def trimer_check():
    p = Patch(load_json(HERE / "bulk" / "bulk.json")).pairs
    for A, B in zip(triple(p, 2, 6, 10), triple(p, 0, 4, 7), strict=True):
        out = {}
        for sign, word in [(1, A), (-1, B)]:
            for src in [word, project(word, MIRROR, {})]:
                contraction(p, src)
                for t in group():
                    for w, v in translated(src, t):
                        add(out, norm_word(w), sign * v)
        assert not out


def fourth_check():
    p = Patch(load_json(HERE / "bulk" / "bulk.json")).pairs
    for m in (3, 9):
        for j, (A, B) in enumerate(
            zip(triple(p, 2, 6, 10), triple(p, 0, 4, 7), strict=True)
        ):
            out = {}
            # Infer the sign by summing the actual Pauli images for this marked spectator.
            for part, idx, coef in [
                (A, m, 1),
                (B, 5, 1 if m == 3 and j in (2, 4) else -1),
            ]:
                w = jordan(part, onsite(p[idx]))
                for poly in (w, project(w, MIRROR, {})):
                    contraction(p, poly)
                    for t in group():
                        for key, val in translated(poly, t):
                            add(out, norm_word(key), coef * val)
            assert not out, (m, j)


def check(data, g):
    assert data["nspin"] in (0, 24, 33, 51)
    assert all(len(terms) >= data["nspin"] for _, terms in g)
    if len(g) == 3:
        assert data["support"] == SECOND and set(SECOND).isdisjoint({0, 10})
        assert data["templates"] == 8
    else:
        assert len(g) == 2 and data.get("templates", 6) == 6
    out = seam_proof.match(data, [v[0] for v in g])
    spin_values = [F(0)] * data["nspin"]
    for (idx, v), weight in zip(data["witness"], data["probabilities"], strict=True):
        w = row_spin(idx, *g[idx], np.array(v, dtype=np.int64))[out["templates"] + 6 :]
        w = w[: data["nspin"]]
        assert len(w) == len(spin_values)
        for j, t in enumerate(w):
            spin_values[j] += F(weight) * t
    assert all(t == 0 for t in spin_values)
    out["spin_differences_checked"] = len(spin_values)
    return out


def verify_family(gs, folder):
    # The additional two templates do not change the basis, moments or spin corrections.
    old = [((a[:6], w, h, st), ops) for (a, w, h, st), ops in gs[:2]]
    ans = {"earlier_six": check(jsonload(folder / "fourth-signed.json.gz"), old)}
    records = [
        folder / "eight-occupations.json.gz",
        *sorted(folder.glob("eight-spin-*.json.gz")),
    ]
    for p in records:
        data = jsonload(p)
        ans[p.name] = check(data, gs)
    for k, v in ans.items():
        print(k, {a: b for a, b in v.items() if a != "common_energy"}, flush=True)
    return ans


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    orbit_check()
    trimer_check()
    fourth_check()
    print(
        "All 51 signed terms cancel in the lattice sum and vanish on the arm-free compression.",
        flush=True,
    )
    systems = prepare()
    ans = verify_family(systems, ROOT)
    if len(sys.argv) > 1:
        jwrite(Path(sys.argv[1]), ans)
    if (ROOT / "seam-check.json").exists():
        assert ans == load_json(ROOT / "seam-check.json")
        print("All ensemble claims match the recorded checks.", flush=True)
