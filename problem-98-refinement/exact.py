"""Full, cache-free PSD proof of the rational input. Only the proposal grid changes."""

from pathlib import Path
import sys
from fractions import Fraction as F
from tempfile import TemporaryDirectory
import numpy as np

R = Path(__file__).resolve().parent
B = R.parent / "problem-98-bridges"
C = R.parent / "problem-98-correlations"
sys.path[:0] = [str(B), str(C)]
from verify import prove, overlap_verify as ov, check, explicit_physical
from pin import pin
from mix_guides import mix
from pencil import jsonload

LOSS = F(9, 125000)
G = F(153951, 250000)
H = F(9, 100)
folder = R / "bulk"


def fixed(M, scratch):
    n = M.shape[0]
    if n < 2200:
        return old(M, scratch)
    plan = {4719: [(30, 20), (31, 21)], 13156: [(31, 20), (31, 21)], 37037: [(31, 19)]}
    for bits, shift in plan[n]:
        try:
            with TemporaryDirectory(dir=scratch) as temp:
                res = prove.verify_disk_gram(M, temp, bits=bits, shift_bits=shift)
            assert res["min_integer_margin"] > 0
            return res
        except (ArithmeticError, np.linalg.LinAlgError) as e:
            print("grid retry", n, bits, shift, e, flush=True)
    raise ArithmeticError(f"Could not prove order {n}")


old = prove.certify_part


def replay(scratch, out):
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    a, b = ov.make, prove.certify_part
    try:
        ov.make = lambda rec, g: explicit_physical(rec, g, H)
        prove.certify_part = fixed
        check(folder, out, scratch, 512)
    finally:
        ov.make, prove.certify_part = a, b


if __name__ == "__main__":
    assert mix(sorted((R / "input").glob("step-*.gz"))) == jsonload(
        folder / "guide.json.gz"
    )
    with TemporaryDirectory(dir=sys.argv[1]) as t:
        here = Path(t) / "bulk"
        pin(folder / "guide.json.gz", here, LOSS)
        for f in ("bulk.json", "bulk-parent.json"):
            assert (here / f).read_bytes() == (folder / f).read_bytes()
        replay(Path(t), Path(sys.argv[2]))
