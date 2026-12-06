"""Rebuild the physical operators from exact orbit differences.
The local positivity calculations are independent of the floating point search.
"""

from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from itertools import product
from tempfile import TemporaryDirectory
import argparse, hashlib, json, sys, resource, time, gc
import numpy as np
from scipy.sparse.csgraph import connected_components

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "problem-98-correlations"))
import verify as physical
import vacuum
from verify import prove, overlap_verify as ov, group, endpoints
from certificate import transform
from pencil import jsonload, jwrite
from coordinates import coordinates
from freeze_correlations import freeze


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def pin(snap, dst, alpha):
    d = jsonload(snap)
    assert d["goal"] == 0.63 and d["h"] == 0.09 and d["parents"] == ["cache"]
    assert d["mode"] in ("incidence", "coherence")
    assert len(d["masks"]) == 1
    with TemporaryDirectory() as x:
        t = Path(x)
        m, v = coordinates(t, d)
        freeze(t, snap, dst, -alpha, replace_g=F(63, 100), prebuilt=(m, v))
    p = dst / "bulk.json"
    s = jsonload(p)
    s.update(
        mark=d["masks"][0], mode=d["mode"], coherence=str(F(str(d.get("coherence", 1))))
    )
    if d["mode"] == "incidence":
        s.update(square_masks=d["masks"], per_square_penalty=str(F(str(d["charge"]))))
    jwrite(p, s)


def centre(d):
    x, y, z = map(min, zip(*d))
    assert (x - y) % 2 == 0
    p = (x - y) // 2, (x + y) // 2, z
    assert set(endpoints(p)) == set(d)
    return p


def signature(pts):
    i, j, k = map(min, zip(*pts))
    return ((i + j) % 2, k % 2, tuple(sorted((u - i, v - j, z - k) for u, v, z in pts)))


def edge_orbit(G, f, marks):
    assert f == 9 and marks == [380] and len(group()) == 32
    observed = Counter()
    for sym in group():
        sites = {
            centre([transform(s, sym) for s in pair])
            for j, pair in enumerate(G[:f])
            if marks[0] >> j & 1
        }
        assert len(sites) == 6
        observed[signature(sites)] += 1
    expected = Counter()
    for r, z, a, b, k in product((0, 1), (0, 1), (0, 1), (0, 1), (-1, 1)):
        face = {(r + i, j, z) for i, j in product((0, 1), repeat=2)}
        roof = {(u, v, w + k) for u, v, w in face if (u - r, v)[a] == b}
        assert len(roof) == 2
        expected[signature(face | roof)] += 1
    assert observed == expected and len(expected) == 32
    return {str(key): "1/8" for key in sorted(observed)}


def read_spec(folder):
    path = folder / "bulk.json"
    s = jsonload(path)
    assert (
        s["parent"] == "bulk-parent.json"
        and digest(folder / s["parent"]) == s["parent_sha256"]
    )
    rec = jsonload(folder / s["parent"])
    assert len(rec["points"]) == 9 and len(rec["extra"]) == 2
    assert F(s["coupling"]) == F(63, 100) and F(s["interlayer"]) == F(9, 100)
    assert F(s["constant_lift"]) == 0 and "damping" not in s
    assert F(s["per_dimer_lift"]) < 0
    assert s["mark"] == 380
    if s["mode"] == "incidence":
        assert (
            s["square_masks"] == [380]
            and F(s["per_square_penalty"]) > 0
            and F(s["coherence"]) == 1
        )
    else:
        assert (
            s["mode"] == "coherence"
            and not s["square_masks"]
            and not F(s["per_square_penalty"])
        )
        assert 0 <= F(s["coherence"]) < 1
    return s, rec


def attenuate(matrix, states, den, mark, rho):
    if rho == 1:
        return matrix, den
    m = matrix.copy()
    hits = np.ones(len(states), dtype=bool)
    for i in range(9):
        if mark >> i & 1:
            hits &= ((states >> (2 * i)) & 3) != 0
    assert 0 <= rho < 1 and int(abs(m.data).max()) * rho.denominator < 2**59
    cross = np.repeat(hits, np.diff(m.indptr)) != hits[m.indices]
    m.data *= np.where(cross, rho.numerator, rho.denominator)
    m.eliminate_zeros()
    assert (m - m.T).nnz == 0
    return m, int(den) * rho.denominator


def keys(d):
    return [
        (
            a["mask"],
            a["parity"],
            a["dimension"],
            a["denominator"],
            a["sector_sha256"],
            a["sha256"],
        )
        for a in d["blocks"]
    ]


def run(folder, scratch, positive, report, tile=512):
    start = time.monotonic()
    prove.enable()
    s, rec = read_spec(folder)
    rho = F(s["coherence"])
    G = tuple(tuple(map(tuple, g)) for g in s["groups"])
    assert len(G) == 11 and [len(g) for g in G] == [2] * 9 + [1, 1]
    hz = edge_orbit(G, 9, [s["mark"]])
    with TemporaryDirectory(dir=scratch) as tmp:
        pin(folder / "guide.json.gz", Path(tmp), -9 * F(s["per_dimer_lift"]))
        for f in ["bulk.json", "bulk-parent.json"]:
            assert (folder / f).read_bytes() == (Path(tmp) / f).read_bytes()
    nz = vacuum.test_parent(rec, F(63, 100))
    assert ov.local_base(rec, G).passive == [1, 4, 7]
    for pair in G[:9]:
        ov.dimer_weights([pair], 1)
    print(
        "Regenerated inputs. Vertex, edge, magnetization and vacuum tests:",
        nz,
        flush=True,
    )
    parts = []

    def observe(mask, states, mat, den):
        m, q = attenuate(mat, states, den, s["mark"], rho)
        fp = prove.fingerprint(mask, states, m, q)
        for sign, A in zip(
            (1, -1), prove.spin_flip_blocks(m, states, rec), strict=True
        ):
            sha = prove.block_fingerprint(A, mask, sign, q)
            proofs = []
            if positive:
                ncomp, labels = connected_components(A, directed=False)
                for i in range(ncomp):
                    ix = np.flatnonzero(labels == i)
                    sub = A if ncomp == 1 else A[ix, :][:, ix]
                    proofs.append(prove.certify_part(sub, scratch))
                assert sum(z.get("order", z.get("n")) for z in proofs) == A.shape[0]
            parts.append(
                dict(
                    mask=int(mask),
                    parity=sign,
                    dimension=A.shape[0],
                    denominator=int(q),
                    sector_sha256=fp,
                    sha256=sha,
                    proofs=proofs,
                )
            )
            print(
                "verified" if positive else "hashed", mask, sign, A.shape[0], flush=True
            )
            gc.collect()

    old_squares = ov.square_weights
    old_factor = prove.verify_disk_gram
    old_make = ov.make
    try:
        assert 16 <= tile <= 512
        prove.verify_disk_gram = lambda *args, **kw: old_factor(*args, **kw, tile=tile)
        if s["mode"] == "incidence":
            ov.square_weights = edge_orbit
        ov.make = lambda rec, g: physical.explicit_physical(rec, g, F(9, 100))
        checks = ov.verify(s, rec, False, sector_observer=observe)
    finally:
        ov.square_weights = old_squares
        prove.verify_disk_gram = old_factor
        ov.make = old_make
    assert (
        len(parts) == 16
        and sum(v["dimension"] for v in parts) == checks["total_dimension"] == 184754
    )
    assert sum(v["dimension"] == 37037 for v in parts) == 2
    assert checks["periodic_support"]["minimum_even_sides"] == [4, 4, 4]
    checks.update(
        mode=s["mode"],
        blocks=parts,
        full_positivity=positive,
        coherence=str(rho),
        mark=s["mark"],
        operator_hash=digest(folder / "bulk.json"),
        vacuum_terms=nz,
        coefficient_D=str(-9 * F(s["per_dimer_lift"])),
        penalty_per_incidence=str(F(s["per_square_penalty"]) / 8),
        orbit_classes=len(hz),
        interlayer=s["interlayer"],
        elapsed_seconds=round(time.monotonic() - start, 3),
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1 if sys.platform == "darwin" else 1024),
    )
    old = folder / "proof.json"
    if old.exists():
        a = jsonload(old)
        assert keys(a) == keys(checks) and a["operator_hash"] == checks["operator_hash"]
        assert a["full_positivity"] and old.resolve() != report.resolve()
        print("All 16 matrix fingerprints matched.", flush=True)
    print("Fresh integer positivity checks:", positive, flush=True)
    report.write_text(json.dumps(checks, indent=2) + "\n")


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("report", type=Path)
    p.add_argument("--scratch", type=Path, default=Path("/tmp"))
    p.add_argument("--tile", type=int, default=512)
    p.add_argument("--positive", action="store_true")
    a = p.parse_args()
    run(a.folder, a.scratch, a.positive, a.report, a.tile)
