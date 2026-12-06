"""Estimate sector-dependent corrections and store integer blocks for diagnostics only."""

from pathlib import Path
import sys, json, time
from fractions import Fraction as F
from scipy import sparse
import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "problem-98-correlations"))
from verify import overlap_verify as ov, prove, explicit_physical
from pencil import jsonload
from engine import fargs
import engine


def inspect(folder, out):
    start = time.monotonic()
    prove.enable()
    engine.init(out)
    spec = jsonload(folder / "bulk.json")
    rec = jsonload(folder / "bulk-parent.json")
    assert F(spec["coupling"]) == F(153951, 250000)
    # Explore the unlifted matrix. Never change the pinned file.
    spec["per_dimer_lift"] = "0"
    stats = {}

    def observe(mask, state, mat, q):
        n = len(state)
        d = sum(((state >> (2 * i)) & 3) != 0 for i in range(9))
        z = sum(((state >> (2 * i)) & 1) == 0 for i in range(9))
        w = 1 + z % 2
        assert d.min() > 0 and np.all((1 <= w) & (w <= 2))
        duty = sparse.diags(d * w, format="csr", dtype=np.int64)
        norm = sparse.diags(w, format="csr", dtype=np.int64)
        for t, M, A, I in zip(
            [1, -1],
            *(prove.spin_flip_blocks(v, state, rec) for v in (mat, duty, norm)),
            strict=True,
        ):
            M.sort_indices()
            d = A.diagonal()
            w = I.diagonal()
            assert A.nnz == I.nnz == len(d) and min(d) > 0 and np.all(d % w == 0)
            tag = str(mask) + ("+" if t == 1 else "-")
            np.savez(
                out / (tag + ".npz"), a=M.data, b=M.indices, c=M.indptr, s=q, d=d, w=w
            )
            W = sparse.diags(np.sqrt((9.0 / q) / d))
            mat0 = (W @ M @ W).tocsr()

            def op(x):
                y = np.empty_like(x)
                engine.lib.step(
                    len(x), *fargs(mat0.data, mat0.indices, mat0.indptr, x, y)
                )
                return y - 0.09 * x

            B = LinearOperator(mat0.shape, matvec=op, dtype=float)
            e, v = eigsh(
                B,
                k=1,
                which="SA",
                ncv=58,
                tol=8e-7,
                v0=np.random.default_rng(6143).normal(size=len(d)),
            )
            s = float(e[0] + 0.09)
            stats[tag] = [s, float(np.linalg.norm(mat0 @ v[:, 0] - s * v[:, 0]))]
            print(
                tag,
                round(1e6 * s, 3),
                stats[tag][-1],
                len(d),
                round(time.monotonic() - start, 2),
                flush=True,
            )
            (out / "estimates.json").write_text(json.dumps(stats))

    original = ov.make
    try:
        ov.make = lambda rec, g: explicit_physical(rec, g, F(9, 100))
        ov.verify(spec, rec, False, sector_observer=observe)
    finally:
        ov.make = original
    assert len(stats) == 16


if __name__ == "__main__":
    inspect(ROOT / "bulk", Path(sys.argv[1]))
