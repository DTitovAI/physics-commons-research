"""Check all nonvacuum spin sectors of a rational certificate with bounded memory."""

import argparse
import gc
import hashlib
import json
from pathlib import Path
import resource
import sys
from tempfile import TemporaryDirectory
from time import monotonic
import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh
import tube_psd  # noqa: F401 -- expose the sibling certificate modules before importing reproduce.
from reproduce import fingerprint
from overlap_verify import enable, load_json, verify
from verify_mixed import spin_flip_blocks
from replay_large import block_fingerprint
from bounded_gram import verify_disk_gram
from compact_gram import verify_block


def certify_part(M, scratch):
    if M.shape[0] < 2200:
        result = verify_block(M, verbose=False)
        assert result["margin"] > 0
        return result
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
    grids = ((29, 0), (29, -1), (30, 0), (30, 1), (31, 0), (31, 1))
    if M.shape[0] > 25000:
        grids = ((31, 0), (31, 1), (31, -1), (30, 0), (30, -1))
    for bits, delta in grids:
        try:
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


def check(certificate, report, scratch):
    if not __debug__:
        raise RuntimeError("Run the verifier with Python assertions enabled")
    enable()
    start = monotonic()
    spec = load_json(certificate)
    pp = certificate.parent / spec["parent"]
    assert hashlib.sha256(pp.read_bytes()).hexdigest() == spec["parent_sha256"]
    rec = load_json(pp)
    parts = []
    scratch.mkdir(parents=True, exist_ok=True)

    def observe(mask, states, matrix, den):
        sector_sha = fingerprint(mask, states, matrix, den)
        for parity, m in zip(
            (1, -1), spin_flip_blocks(matrix, states, rec), strict=True
        ):
            if not m.shape[0]:
                continue
            ncom, lab = connected_components(m, directed=False)
            sha = block_fingerprint(m, mask, parity, den)
            result = []
            for j in range(ncom):
                ix = np.flatnonzero(lab == j)
                a = m if ncom == 1 else m[ix, :][:, ix]
                result.append(certify_part(a, scratch))
            parts.append(
                dict(
                    mask=int(mask),
                    sector_sha256=sector_sha,
                    parity=parity,
                    dimension=m.shape[0],
                    denominator=den,
                    sha256=sha,
                    proofs=result,
                )
            )
            print("verified", mask, parity, m.shape[0], flush=True)
            gc.collect()

    summary = verify(spec, rec, False, sector_observer=observe)
    assert sum(p["dimension"] for p in parts) == summary["total_dimension"]
    assert (
        sum(v["order"] if "order" in v else v["n"] for p in parts for v in p["proofs"])
        == summary["total_dimension"]
    )
    summary.update(
        full_positivity=True,
        blocks=parts,
        certificate_sha256=hashlib.sha256(certificate.read_bytes()).hexdigest(),
        elapsed_seconds=round(monotonic() - start, 2),
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1 if sys.platform == "darwin" else 1024),
    )
    report.write_text(json.dumps(summary, indent=2) + "\n")
    print("verified all blocks", len(parts), summary["total_dimension"], flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("certificate", type=Path)
    ap.add_argument("report", type=Path)
    ap.add_argument("--scratch", type=Path, default=Path("/tmp"))
    z = ap.parse_args()
    check(z.certificate, z.report, z.scratch)
