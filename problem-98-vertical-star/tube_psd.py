"""Certify a small integer symmetric matrix using the previously published tiled Gram verifier."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "problem-98-overlap"
if not PREVIOUS.is_dir():
    PREVIOUS = HERE.parents[1] / "research-2026-12-05" / "problem-98-overlap"
sys.path.insert(0, str(PREVIOUS))
from bounded_gram import verify_disk_gram


def certify_part(M, scratch):
    # A floating estimate selects the shift only. Acceptance uses exact integer residuals.
    maxentry = max(abs(int(M.data.min())), abs(int(M.data.max())))
    power = maxentry.bit_length() + 2
    eig = eigsh(
        M.astype(np.float64) / (1 << power),
        k=1,
        which="SA",
        v0=np.random.default_rng(1009).standard_normal(M.shape[0]),
        tol=2e-4,
        ncv=30,
        return_eigenvectors=False,
    )[0]
    if eig <= 0:
        raise ArithmeticError(f"Nonpositive spectral estimate {eig}")
    initial = max(4, int(np.ceil(-np.log2(0.67 * eig))))
    for bits, delta in ((29, 0), (29, -1), (30, 0), (30, 1), (31, 0), (31, 1)):
        try:
            # Keep the reserved diagonal below the exact row-sum overflow guard.
            shift = max(initial + delta, 2 * bits + (M.shape[0] + 2).bit_length() - 60)
            with TemporaryDirectory(dir=scratch, prefix="pc98-gram-") as dest:
                result = verify_disk_gram(
                    M, dest, bits=bits, shift_bits=shift
                )
            assert result["min_integer_margin"] > 0
            return result
        except (ArithmeticError, np.linalg.LinAlgError) as exc:
            print("alternative shift after", str(exc), flush=True)
    raise ArithmeticError(f"Could not certify order {M.shape[0]}, guide {eig}")
