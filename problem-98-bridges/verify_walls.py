"""Exact vertical-face identity and all-block positivity replay at the physical couplings."""

from pathlib import Path
import sys, argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "problem-98-correlations"))
import verify as verifier
from certificate import group, transform
from mixed_cells import endpoints
from pencil import load_json, jwrite
import overlap_verify


def walls(groups, f, masks):
    assert masks and len(set(masks)) == len(masks)
    total = Counter()
    for mask in masks:
        assert isinstance(mask, int) and 0 < mask < 1 << f and mask.bit_count() == 4
        selected = [groups[i] for i in range(f) if mask >> i & 1]
        for sym in group():
            pts = set()
            for d in selected:
                pair = {transform(s, sym) for s in d}
                x, y, z = map(min, zip(*pair))
                assert (x - y) % 2 == 0
                p = (x - y) // 2, (x + y) // 2, z
                assert set(endpoints(p)) == pair
                pts.add(p)
            u, v, z = map(min, zip(*pts))
            axis = next(
                j for j in (0, 1) if max(a[j] for a in pts) > min(a[j] for a in pts)
            )
            assert pts == {
                (u + i * (axis == 0), v + i * (axis == 1), z + k)
                for i, k in product((0, 1), repeat=2)
            }
            total[((u + v) % 2, z % 2, axis)] += F(4, len(group()) * len(masks))
    assert total == {k: F(1, 2) for k in product(range(2), repeat=3)}
    return {str(k): str(v) for k, v in sorted(total.items())}


def check(folder, report, scratch, tile):
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    spec = load_json(folder / "bulk.json")
    assert spec.get("motif") == "walls" and "damping" not in spec
    assert F(spec["interlayer"]) == F(9, 100) and F(spec["coupling"]) == F(63, 100)
    assert (
        F(spec["per_dimer_lift"]) < 0
        and F(spec["constant_lift"]) == 0
        and F(spec["per_square_penalty"]) > 0
    )
    raw = load_json(folder / spec["parent"])
    assert sum(len(x) == 2 for x in spec["groups"]) == len(raw["points"])
    expected = walls(spec["groups"], len(raw["points"]), spec["square_masks"])
    old = overlap_verify.square_weights
    try:
        overlap_verify.square_weights = walls
        verifier.check(folder, report, scratch, tile)
    finally:
        overlap_verify.square_weights = old
    d = load_json(report)
    assert d["square_orbit_weights"] == expected
    d.update(
        motif="vertical_faces",
        coefficient_on_D=str(-F(spec["per_dimer_lift"]) * len(raw["points"])),
        coefficient_on_face_sum=str(-F(spec["per_square_penalty"]) / 2),
    )
    jwrite(report, d)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("report", type=Path)
    ap.add_argument("--scratch", type=Path, default=Path("/tmp"))
    ap.add_argument("--tile", type=int, default=512)
    args = ap.parse_args()
    check(args.folder, args.report, args.scratch, args.tile)
