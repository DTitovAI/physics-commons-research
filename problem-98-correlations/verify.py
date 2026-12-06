"""Replay the exact block checks. Also check quadratic parents for general h."""

import sys, argparse, json, hashlib
from pathlib import Path
from fractions import Fraction as F

HERE = Path(__file__).resolve().parent
PRE = HERE.parent / "problem-98-vertical-star"
if not PRE.is_dir():
    PRE = HERE.parent / "problem-98-joined"
sys.path.insert(0, str(PRE))
import prove
import overlap_verify
import layer_identity as identities
from certificate import add, dot, group, norm_word, quantize, translated
from mixed_cells import endpoints
from quadratic import expanded_atoms
from verify_mixed import check_periodic_support
from itertools import product


def explicit_physical(record, coupling, interlayer, rho=F(1)):
    """Expand every monomial, including both orders of each noncommuting product."""
    assert all(
        op[0]
        in ("q", "p", "v", "jordan", "tt", "tt2", "hop", "conditional", "qq", "sum")
        for op in record["operators"]
    )
    if interlayer == 0:
        assert all(point[2] == 0 for point in (*record["points"], *record["extra"]))
    poly = {}
    atoms = expanded_atoms(record["points"], record["extra"], record["operators"])
    for w, atom in zip(quantize(record, coupling), atoms, strict=True):
        for word, value in atom.items():
            add(poly, word, w * value)
    average = {}
    footprints = []
    for sym in group():
        image = translated(poly, sym)
        footprints.append(dict(matrix=[(1, word) for word, value in image if value]))
        for word, value in image:
            add(average, norm_word(word), F(4, len(group())) * value)
    expected = {(): F(3)}

    def put(left, right, weight):
        for word, value in dot(left, right).items():
            add(expected, norm_word(word), weight * value)

    for x, y, z in product(range(2), repeat=3):
        for r in ((x + 1, y, z), (x, y + 1, z)):
            put(((x, y, z),), (r,), coupling * rho)
        if x == y:
            a, b = endpoints((0, x, z))
            put((a,), (b,), 1)
            if rho != 1:
                # Two positive directions of the square lattice of dimer centres.
                for cell in ((1, x, z), (0, x + 1, z)):
                    put((a, b), endpoints(cell), coupling * (1 - rho) / 2)
            if interlayer:
                put((a, b), endpoints((0, x, z + 1)), interlayer)
    assert average == expected
    return {"terms": footprints}


def extended_identity(record, coupling, interlayer):
    return check_periodic_support(explicit_physical(record, coupling, interlayer))


def check(folder, report, scratch, tile=256):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    spec = json.loads((folder / "bulk.json").read_text())
    old_identity = identities.verify_simple_parent
    old_make = overlap_verify.make
    gram = prove.verify_disk_gram
    try:
        assert 16 <= tile <= 512
        prove.verify_disk_gram = lambda *args, **kw: gram(*args, **kw, tile=tile)
        identities.verify_simple_parent = extended_identity
        if "damping" in spec:
            rho = F(spec["damping"])
            h = F(spec["interlayer"])
            assert 0 < rho < 1 and h == F(9, 100) and F(spec["coupling"]) == F(63, 100)
            # The bulk verifier normally checks the undamped Hamiltonian.
            # Here the independently constructed reference includes the diagonal part.
            overlap_verify.make = lambda rec, g: explicit_physical(rec, g, h, rho)
        prove.check(folder / "bulk.json", report, scratch)
        if "damping" in spec:
            content = json.loads(report.read_text())
            content["damping"] = str(rho)
            report.write_text(json.dumps(content, indent=2) + chr(10))
    finally:
        identities.verify_simple_parent = old_identity
        overlap_verify.make = old_make
        prove.verify_disk_gram = gram


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("report", type=Path)
    ap.add_argument("--scratch", type=Path, default=Path("/tmp"))
    ap.add_argument("--tile", type=int, default=256)
    args = ap.parse_args()
    check(args.folder, args.report, args.scratch, args.tile)
