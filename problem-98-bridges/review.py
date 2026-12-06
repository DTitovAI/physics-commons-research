"""Audit two certificates. Default: rebuild all integer matrices, not their PSD tests.
Use --positive for a fresh complete positive-definiteness check of every component.
"""

import argparse, hashlib, json, sys, subprocess
from pathlib import Path
from itertools import product
from fractions import Fraction as F
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
PRE = ROOT.parent / "problem-98-correlations"
sys.path.insert(0, str(PRE))
import vacuum
import verify
from verify import prove, overlap_verify
from verify_walls import walls
from pin import pin
import locality, surplus, star
from mix_guides import mix
from pencil import jsonload


def read(p):
    return json.loads(p.read_bytes())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ids(d):
    keys = ("mask", "parity", "dimension", "denominator", "sector_sha256", "sha256")
    return sorted(tuple(b[k] for k in keys) for b in d["blocks"])


def audit(folder, report):
    f = folder / "bulk.json"
    s = read(f)
    assert report["certificate_sha256"] == sha(f)
    assert (
        s["parent"] == "bulk-parent.json"
        and sha(folder / s["parent"]) == s["parent_sha256"]
    )
    assert (
        len(read(folder / s["parent"])["points"])
        == sum(len(g) == 2 for g in s["groups"])
        == 9
    )
    assert F(s["interlayer"]) == F(report.get("interlayer", "9/100")) == F(9, 100)
    assert "damping" not in s and F(s["constant_lift"]) == 0
    for key in ("coupling", "per_dimer_lift", "per_square_penalty", "constant_lift"):
        assert F(s[key]) == F(report[key])
    if folder.name == "walls":
        assert s["motif"] == "walls" and s["square_masks"] == [15, 60]
        assert (
            walls(s["groups"], 9, s["square_masks"]) == report["square_orbit_weights"]
        )
        assert report["motif"] == "vertical_faces"
        assert F(s["coupling"]) == F(63, 100)
        assert (
            -9 * F(s["per_dimer_lift"]) == F(report["coefficient_on_D"]) == F(9, 5000)
        )
        assert (
            F(s["per_square_penalty"]) / 2
            == -F(report["coefficient_on_face_sum"])
            == locality.B
        )
    else:
        assert (
            folder.name == "bulk"
            and s["square_masks"] == []
            and not report["square_orbit_weights"]
        )
        assert F(s["per_square_penalty"]) == 0 and F(s["coupling"]) == F(153949, 250000)
        assert 9 * F(s["per_dimer_lift"]) == F(63, 500000)
    assert report["periodic_support"]["minimum_even_sides"] == [4, 4, 4]
    assert report["full_positivity"] is True
    assert len(report["blocks"]) == 16
    assert {(b["mask"], b["parity"]) for b in report["blocks"]} == set(
        product(range(8), (1, -1))
    )
    assert (
        sum(b["dimension"] for b in report["blocks"])
        == report["total_dimension"]
        == 184754
    )
    assert sum(b["dimension"] == 37037 for b in report["blocks"]) == 2
    for b in report["blocks"]:
        assert b["denominator"] == report["common_denominator"]
        assert b["dimension"] == sum(p.get("order", p.get("n")) for p in b["proofs"])
        assert all(
            len(bytes.fromhex(b[key])) == 32 for key in ("sha256", "sector_sha256")
        )
        for p in b["proofs"]:
            assert p.get("min_integer_margin", p.get("margin", 0)) > 0
            assert p.get("positivity_recomputed", True) and p.get(
                "positive_definite", True
            )
    return dict(
        sha256=sha(f),
        report_sha256=sha(folder / "proof.json"),
        blocks=len(report["blocks"]),
        dimension=report["total_dimension"],
        peak_rss_bytes=report["peak_rss_bytes"],
        seconds=report["elapsed_seconds"],
        orbit_differences=len(s["terms"]),
    )


def summary():
    out = {n: audit(ROOT / n, read(ROOT / n / "proof.json")) for n in ("walls", "bulk")}
    s = read(ROOT / "bulk" / "bulk.json")
    t = F(s["coupling"])
    sigma = 9 * F(s["per_dimer_lift"])
    c = 1 - F(3, 2) * F(s["interlayer"])
    g0 = t * c / (c + sigma)
    g = F(615706, 10**6)
    gap = c - g * (c + sigma) / t
    assert g < g0 < g + F(1, 10**6) and gap == F(67761, 153949000000) > 0
    assert F(63, 100) - g == F(7147, 500000)
    out.update(
        stability_endpoint=str(g0),
        rounded_g=str(g),
        gap_at_rounded_g=str(gap),
        h="9/100",
        at_target={
            "g": "63/100",
            "D": str(F(9, 5000)),
            "W": str(-locality.B),
            "necessary_strict_ratio_W_over_D": str(F(9, 5000) / locality.B),
        },
    )
    gains = surplus.implications(
        {n: read(ROOT / n / "proof.json") for n in surplus.SHARES}
    )
    star.polynomial()
    assert star.orbit() == 109
    assert (
        F(gains["anchor_g"]) == star.Q
        and F(gains["anchor_coefficient"]) == 1 - 4 * star.Q
    )
    assert F(gains["vertical_only_endpoint"]) == F(26633177, 43256170)
    assert F(gains["coefficient_D"]) == locality.D and F(gains["rounded_g"]) == F(
        615710, 10**6
    )
    assert F(gains["gap"]) == F(47193, 285398000000) and F(gains["exact_g"]) == F(
        504958273, 820123400
    )
    assert F(gains["strict_wall_ratio"]) == locality.D / locality.B
    out = {
        "certificates": {n: out.pop(n) for n in surplus.SHARES},
        "before_using_residual_margins": out,
        "with_residual_margins": json.loads(json.dumps(gains)),
    }
    assert locality.checks() == read(ROOT / "locality.json")
    return out


def rebuild(folder, temp):
    """Reconstruct from fixed coordinates, verify the identity, hash every signed matrix."""
    name = folder.name
    if name == "bulk":
        assert mix(sorted((ROOT / "starts").glob("full-*.gz"))) == jsonload(
            folder / "guide.json.gz"
        )
    dst = temp / name
    pin(
        folder / "guide.json.gz",
        dst,
        {"walls": F(9, 5000), "bulk": F(63, 500000)}[name],
    )
    for f in ("bulk.json", "bulk-parent.json"):
        assert (folder / f).read_bytes() == (dst / f).read_bytes()
    s = read(dst / "bulk.json")
    rec = read(dst / s["parent"])
    print(
        name,
        "vacuum columns checked on parent terms",
        vacuum.test_parent(rec, F(s["coupling"])),
        flush=True,
    )
    verify.explicit_physical(rec, F(s["coupling"]), F(s["interlayer"]))
    G = tuple(tuple(tuple(p) for p in grp) for grp in s["groups"])
    prove.enable()
    assert overlap_verify.local_base(rec, G).passive == [1, 4, 7]
    for pair in G[:9]:
        overlap_verify.dimer_weights([pair], 1)
    blocks = []

    def observe(mask, states, matrix, den):
        sector = prove.fingerprint(mask, states, matrix, den)
        for parity, m in zip(
            (1, -1), prove.spin_flip_blocks(matrix, states, rec), strict=True
        ):
            blocks.append(
                (
                    int(mask),
                    parity,
                    m.shape[0],
                    den,
                    sector,
                    prove.block_fingerprint(m, mask, parity, den),
                )
            )

    orig = overlap_verify.square_weights
    try:
        if name == "walls":
            overlap_verify.square_weights = walls
        prove.enable()
        check = overlap_verify.verify(s, rec, False, sector_observer=observe)
    finally:
        overlap_verify.square_weights = orig
    assert len(blocks) == 16 and check["total_dimension"] == 184754
    print(
        name,
        "rebuilt",
        len(blocks),
        "signed matrices. Positivity not recomputed in this step.",
        flush=True,
    )
    return sorted(blocks)


def run(names, output, positive, scratch, tile):
    output.mkdir(parents=True, exist_ok=True)
    scratch.mkdir(parents=True, exist_ok=True)
    for name in names:
        folder = ROOT / name
        with TemporaryDirectory(dir=scratch) as temp:
            matrices = rebuild(folder, Path(temp))
        archived = read(folder / "proof.json")
        audit(folder, archived)
        surplus.credit(name, archived)
        assert matrices == ids(archived)
        print(name, "all block hashes match the archive.", flush=True)
        if positive:
            fresh = output / (name + ".json")
            assert fresh.resolve() != (folder / "proof.json").resolve()
            script = ROOT / "verify_walls.py" if name == "walls" else PRE / "verify.py"
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(script),
                    str(folder),
                    str(fresh),
                    "--scratch",
                    str(scratch),
                    "--tile",
                    str(tile),
                ],
                check=True,
            )
            record = read(fresh)
            audit(folder, record)
            surplus.credit(name, record)
            assert ids(record) == matrices
            print(
                name,
                "positivity recomputed for all 16 blocks. Peak RSS bytes",
                record["peak_rss_bytes"],
                flush=True,
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--scratch", type=Path, default=Path("/tmp"))
    ap.add_argument("--only", nargs="+", choices=("walls", "bulk"))
    ap.add_argument("--positive", action="store_true")
    ap.add_argument("--tile", type=int, default=512)
    a = ap.parse_args()
    run(a.only or ("walls", "bulk"), a.output, a.positive, a.scratch, a.tile)
    if not a.only:
        verdict = summary()
        assert verdict == read(ROOT / "results.json")
        print(
            "Constants and archived reports checked. Fresh positivity tests:",
            a.positive,
        )
