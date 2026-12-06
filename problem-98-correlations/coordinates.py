"""Reconstruct saved coordinates without loading any spectral cache or running the search.

This program uses only coordinates and public parent fragments. It produces the
same rational specifications as freeze_correlations.py, with no large matrix operations.
"""

from pathlib import Path
import argparse
from types import SimpleNamespace
from tempfile import TemporaryDirectory
import numpy as np
from moments import linear_map, coeffseed, vterm
from extend import Enhanced
from quadratics import pairs_of_edges
from pencil import PRE, PREV, HERE, jsonload, jwrite, load_json, F


def materialize(root, nm):
    path = root / nm
    path.mkdir(exist_ok=True)
    if nm == "cache":
        return load_json(PRE / "bulk-parent.json"), jsonload(
            HERE / "bulk" / "seed.json.gz"
        )
    if nm == "mirror":
        record = load_json(HERE / "exploration" / "mirror" / "parent.json")
        jwrite(path / "parent.json", record)
        return record, jsonload(HERE / "exploration" / "mseed.gz")
    spec = load_json(PREV / (nm + ".json"))
    par = load_json(PREV / spec["parent"])
    jwrite(path / "parent.json", par)
    raw = dict(
        base=float(F(spec["coupling"])),
        groups=spec["groups"],
        bonds=spec["bonds"],
        terms=[t[1:] for t in spec["terms"]],
        vector=[0.0] + [t[0] / spec["denominator"] for t in spec["terms"]],
    )
    return par, raw


def coordinates(root, d):
    nm = d["parents"][0]
    par, r = materialize(root, nm)
    mm = SimpleNamespace(raw=r, f=len(par["points"]))
    mm.shape = (len(r["bonds"]) + 1, 1 << mm.f)
    mm.i, mm.a, mm.j, mm.b = np.array(r["terms"], dtype=int).T
    m = Enhanced.__new__(Enhanced)
    m.mods = [mm]
    m.paths = [root / nm]
    m.maps, m.tags, m.coef, m.atoms = linear_map(m.paths, [r], d["order"], d["center"])
    m.count = np.bincount(m.tags)
    h0 = (
        sum(
            w
            for w, op in zip(
                par["rational_certificate"]["numerators"], par["operators"]
            )
            if op[0] == "v"
        )
        / par["rational_certificate"]["denominator"]
    )
    m.offset = [coeffseed(mm, np.array(r["vector"])) + vterm(mm, d["h"] - h0)]
    _, m.orbs = pairs_of_edges(par, d["products"])
    m.qscale = d["qscale"]
    m.qtags = np.repeat(np.arange(len(m.orbs)), [len(v) for v in m.orbs])
    m.qcount = np.bincount(m.qtags)
    x = np.array(d["vector"])
    assert len(x) == 1 + len(m.tags) + len(m.qtags)
    if d.get("search") == "dense_lock":
        from dense_lock import diagonal

        keys, z = diagonal(m, d["damping"])
        assert keys == d["bonds_added"]
        m.offset[0] += z
    m.base = d["base"]
    return m, x


def regenerate(name, folder):
    from freeze_correlations import freeze

    orig = HERE / name
    ref = load_json(orig / "bulk.json")
    src = orig / "guide.json.gz"
    d = jsonload(src)
    f = sum(len(g) == 2 for g in ref["groups"])
    penalty = (
        F(ref["constant_lift"])
        if F(ref["constant_lift"])
        else F(ref["per_dimer_lift"]) * f
    )
    with TemporaryDirectory() as t:
        root = Path(t)
        m, x = coordinates(root, d)
        freeze(root, src, folder, penalty, prebuilt=(m, x))
    for k in ("bulk-parent.json", "bulk.json"):
        assert (orig / k).read_bytes() == (folder / k).read_bytes(), (name, k)
    print("Byte-identical specification and parent", name, flush=True)


if __name__ == "__main__":
    from results import CASES

    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="+", choices=list(CASES))
    a = ap.parse_args()
    with TemporaryDirectory() as dest:
        for n in a.only or CASES:
            regenerate(n, Path(dest) / n)
