"""Evaluate four extra face observables on the exact separating functional."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np

from cells import HERE, NAMES, PROBES, all_spectators, sectors
from verify_ceiling import expectations, make_chunks, quadratic, weights_and_ceiling


def collect(rays, definitions=PROBES, inspect_bulk=None):
    keys = list(rays)
    rows = {}
    probes = {}
    for kind in ("seam", "bulk"):
        def consume(mask, sign, raw, den, wt, occ, features, mats):
            sector = f"{kind}{mask}" + ("p" if sign == 1 else "m")
            selected = [key for key in keys if key.split("_")[0] == sector]
            if not selected:
                return
            whole = {k: (make_chunks(m), d) for k, (m, d) in mats.items()}
            base = None if raw is None else (make_chunks(raw), den)
            original = {k: t for k, t in whole.items() if k in NAMES}
            for key in selected:
                v = rays[key].astype(np.int64)
                rows[key] = expectations(v, wt, occ, features, base, original)
                norm = F(int((wt * v * v) @ occ.sum(axis=1)), occ.shape[1])
                if kind == "bulk" and inspect_bulk is not None:
                    inspect_bulk(key, v, wt, occ, norm)
                values = []
                for op, _, _ in definitions:
                    chunks, d = whole.get(op, ([], 1))
                    values.append(F(quadratic(v, chunks), d) / norm)
                probes[key] = values
        sectors(kind, consume, face_probes=definitions)
    return rows, probes


def run(output):
    with np.load(HERE / "ceiling-vectors.npz", allow_pickle=False) as f:
        rays = {key: f[key] for key in f.files}
    keys = list(rays)
    rows, probes = collect(rays)
    multipliers, upper = weights_and_ceiling(rows, keys)
    assert upper < F(615790, 1000000)
    scale = 10**10
    result = {}
    for i, (name, _, _) in enumerate(PROBES):
        w = sum(c * probes[key][i] for key, c in zip(keys, multipliers))
        lo = w.numerator * scale // w.denominator
        result[name] = dict(grid_denominator=scale, lower_numerator=lo,
                            upper_numerator=lo+1, exactly_zero=(w==0))
    output.write_text(json.dumps(dict(vectors=len(keys), residuals=result), indent=2) + "\n")


def extended(vectors, output):
    with np.load(vectors, allow_pickle=False) as f:
        rays = {key: f[key] for key in f.files}
    definitions = {36: PROBES, 56: all_spectators()}[len(rays)]
    rows, probes = collect(rays, definitions)
    full = {k: (b, r[:-1] + probes[k] + r[-1:]) for k, (b, r) in rows.items()}
    _, upper = weights_and_ceiling(full, list(rays))
    assert upper < F(63,100)
    grid = 10**12
    lo = upper.numerator * grid // upper.denominator
    result = dict(vectors=len(rays), equalities=len(rays), added_fields=[p[0] for p in definitions],
                  grid_denominator=grid, lower_numerator=lo, upper_numerator=lo+1)
    output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--extended", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    if args.extended:
        extended(args.extended, args.output)
    else:
        run(args.output)
