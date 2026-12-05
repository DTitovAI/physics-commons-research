"""Freeze the full-lattice exchange redistribution and compute its exact interpolation endpoint."""

import argparse, hashlib, json
from fractions import Fraction as F
from pathlib import Path
from math import ceil


def freeze(snapshot, source, out, guard):
    x = json.loads(snapshot.read_text())
    rec = json.loads(source.read_text())
    f = len(rec["points"])
    grid = 100000000
    parent = out / "bulk-parent.json"
    parent.write_text(
        json.dumps(
            {
                k: rec[k]
                for k in ("points", "extra", "operators", "rational_certificate")
            },
            separators=(",", ":"),
        )
        + "\n"
    )
    delta, *v = x["vector"]
    t = F(round((x["base"] + delta) * 1000000), 1000000)
    site = F(ceil((max(F(0), -F(str(x["margin"]))) + guard) * 10000000 / f), 10000000)
    coefs = [
        [round(w * grid), *r]
        for w, r in zip(v, x["terms"], strict=True)
        if round(w * grid)
    ]
    obj = dict(
        parent=parent.name,
        parent_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),
        coupling=str(t),
        groups=x["groups"],
        bonds=x["bonds"],
        denominator=grid,
        terms=coefs,
        per_dimer_lift=str(site),
        per_square_penalty="0",
        constant_lift="0",
        square_masks=[],
    )
    (out / "bulk.json").write_text(json.dumps(obj, separators=(",", ":")) + "\n")
    endpoint(obj)


def endpoint(spec):
    t = F(spec["coupling"])
    f = sum(len(s) == 2 for s in spec["groups"])
    sigma = F(spec["per_dimer_lift"]) * f
    c = F(173, 200)
    end = t * c / (c + sigma)
    g = F(int(end * 1000000), 1000000)
    if g == end:
        g -= F(1, 1000000)
    gap = (1 - g / t) * c - g / t * sigma
    assert g < end <= t and gap > 0
    info = dict(
        local_coupling=str(t),
        triplet_penalty=str(sigma),
        exact_endpoint=str(end),
        rounded_g=str(g),
        decimal_g=float(g),
        uniform_gap_at_rounded_g=str(gap),
    )
    print(json.dumps(info))
    return info


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("snapshot", type=Path)
    ap.add_argument("parent", type=Path)
    ap.add_argument("destination", type=Path)
    ap.add_argument("--guard", type=F, default=F(1, 10000))
    a = ap.parse_args()
    freeze(a.snapshot, a.parent, a.destination, a.guard)
