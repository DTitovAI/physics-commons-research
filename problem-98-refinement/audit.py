"""Reconstruct, hash, and calculate the bound with fractions. For fresh Gram factors see exact.py."""

from exact import *
from hashlib import sha256
from itertools import product
import json
import vacuum, star, surplus
from pencil import jwrite


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def load(folder):
    c = folder / "bulk.json"
    s = jsonload(c)
    p = folder / "bulk-parent.json"
    r = jsonload(p)
    assert s["parent"] == p.name and sha(p) == s["parent_sha256"]
    assert F(s["coupling"]) == G and F(s["interlayer"]) == H
    assert 9 * F(s["per_dimer_lift"]) == LOSS and not s["square_masks"]
    assert (
        "damping" not in s
        and not F(s["per_square_penalty"])
        and not F(s["constant_lift"])
    )
    return s, r


def from_inputs(temp):
    assert mix(sorted((R / "input").glob("step-*.gz"))) == jsonload(
        folder / "guide.json.gz"
    )
    dest = temp / "bulk"
    pin(folder / "guide.json.gz", dest, LOSS)
    for f in ("bulk.json", "bulk-parent.json"):
        assert (dest / f).read_bytes() == (folder / f).read_bytes()
    s, r = load(dest)
    prove.enable()
    words = vacuum.test_parent(r, G)
    groups = tuple(tuple(tuple(p) for p in a) for a in s["groups"])
    assert [len(a) for a in groups] == [2] * 9 + [1, 1]
    assert ov.local_base(r, groups).passive == [1, 4, 7]
    for pair in groups[:9]:
        ov.dimer_weights([pair], 1)
    blocks = []

    def observe(mask, st, mat, d):
        k = prove.fingerprint(mask, st, mat, d)
        for t, a in zip((1, -1), prove.spin_flip_blocks(mat, st, r), strict=True):
            blocks.append(
                (int(mask), t, a.shape[0], d, k, prove.block_fingerprint(a, mask, t, d))
            )

    prev = ov.make
    try:
        ov.make = lambda rec, g: explicit_physical(rec, g, H)
        base = ov.verify(s, r, False, sector_observer=observe)
    finally:
        ov.make = prev
    print("reconstructed sector matrices", len(blocks), flush=True)
    return sorted(blocks), base, words


def inspect(report, fresh, report_path=folder / "proof.json"):
    ids, base, words = fresh
    for key in (
        "total_dimension",
        "periodic_support",
        "direct_entries_checked",
        "common_denominator",
        "orbit_differences",
        "square_orbit_weights",
    ):
        assert report[key] == base[key]
    assert report["periodic_support"]["minimum_even_sides"] == [4, 4, 4]
    assert not report["square_orbit_weights"]
    assert report["certificate_sha256"] == sha(folder / "bulk.json")
    assert report["full_positivity"] is True and F(report["per_dimer_lift"]) * 9 == LOSS
    assert (
        F(report["coupling"]) == G
        and not F(report["constant_lift"])
        and not F(report["per_square_penalty"])
    )
    fields = ["mask", "parity", "dimension", "denominator", "sector_sha256", "sha256"]
    blocks = report["blocks"]
    assert len(blocks) == 16 and {(b["mask"], b["parity"]) for b in blocks} == set(
        product(range(8), (1, -1))
    )
    assert ids == sorted(tuple(b[k] for k in fields) for b in blocks)
    assert sum(b["dimension"] for b in blocks) == report["total_dimension"] == 184754
    for b in blocks:
        (p,) = b["proofs"]
        assert surplus.margin(b) > 0
        if "grid" in p:
            assert p["tile"] == 512
    star.polynomial()
    assert star.orbit() == 109
    floors = surplus.floors(report)
    u = F(218, 10**8)
    assert all(mask.bit_count() * u <= bound for mask, bound in enumerate(floors))
    loss = LOSS - 3 * u
    q = star.Q
    c = 1 - 4 * q
    assert 2 * q == H and F(0) < loss < LOSS
    end = (c * G + q * loss) / (c + loss)
    g = F(int(end * 10**6), 10**6)
    gap = c - (c + loss) * (g - q) / (G - q)
    assert g == F(615758, 10**6) and gap > 0
    assert 1 - 2 * H >= gap
    return dict(
        certificate_sha256=report["certificate_sha256"],
        proof_sha256=sha(report_path),
        rebuilt_signed_blocks=len(ids),
        total_dimension=report["total_dimension"],
        vacuum_words=words,
        peak_rss_bytes=report["peak_rss_bytes"],
        seconds=report["elapsed_seconds"],
        h=str(H),
        t=str(G),
        initial_loss=str(LOSS),
        floor_by_mask=list(map(str, floors)),
        credit_each=str(u),
        net_loss=str(loss),
        anchor_g=str(q),
        anchor_c=str(c),
        exact_endpoint=str(end),
        guaranteed_g=str(g),
        gap_in_J=str(gap),
        gain=str(g - F(615710, 10**6)),
        remaining=str(F(63, 100) - g),
    )


def audit(report_path=folder / "proof.json"):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with TemporaryDirectory() as t:
        fresh = from_inputs(Path(t))
    report = jsonload(report_path)
    results = inspect(report, fresh, report_path)
    for path in (
        ("full_positivity",),
        ("blocks", 0, "sha256"),
        ("blocks", 1, "proofs", 0, "margin"),
        ("blocks", 15, "proofs", 0, "min_integer_margin"),
        ("blocks", 10, "proofs", 0, "positivity_recomputed"),
    ):
        wrong = json.loads(json.dumps(report))
        d = wrong
        for key in path[:-1]:
            d = d[key]
        d[path[-1]] = 0
        try:
            inspect(wrong, fresh, report_path)
        except AssertionError:
            pass
        else:
            raise ValueError("mutation missed")
    results.update(mutations_rejected=5, official_check=False)
    return results


if __name__ == "__main__":
    from argparse import ArgumentParser

    p = ArgumentParser(description=__doc__)
    p.add_argument("output", nargs="?", type=Path)
    p.add_argument("--report", type=Path, help="Use a proof just generated by exact.py")
    args = p.parse_args()
    report = args.report or folder / "proof.json"
    print("Checking supplied Gram margins against regenerated matrices.", flush=True)
    print("This step does not refactor matrices. Run exact.py first for a fresh proof.")
    z = audit(report)
    saved = jsonload(R / "results.json")
    if args.report is None:
        assert z == saved
    else:
        # Factor proposals, timings and margins may vary across platforms.
        # inspect() independently verifies that the actual margins pay each charge.
        for key in saved.keys() - {"proof_sha256", "seconds", "peak_rss_bytes", "floor_by_mask"}:
            assert z[key] == saved[key], key
    if args.output is not None:
        if args.output.resolve() in {report.resolve(), (R / "results.json").resolve()}:
            raise ValueError("Use a new output file")
        jwrite(args.output, z)
    print(z["exact_endpoint"], z["guaranteed_g"], z["gap_in_J"])
