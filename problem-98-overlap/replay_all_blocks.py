"""Rebuild all seven certificates and prove positivity of every signed spin-flip block."""
import argparse
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import time

import numpy as np
import scipy
from scipy import sparse
from scipy.sparse.linalg import eigsh

from bounded_gram import verify_disk_gram
from replay_large import PARITIES, block_fingerprint, peak_bytes, write_json

ROOT = Path(__file__).resolve().parent
MAIN = ("unrestricted", "target-energy")
CASES = MAIN + ("square-lower", "square-upper", "planar-target", "coupled-positive", "weak-layer-target")
REFERENCE = ROOT / "matrix-fingerprints.json"


def rebuild(case, directory):
    from reproduce import certificate_weights, enable, fingerprint, load_json, physical_inputs, verify
    from verify_mixed import spin_flip_blocks

    enable()
    spec, parent, vacuum_columns = physical_inputs(case)
    reference = load_json(REFERENCE)[case]
    blocks = []
    sector_hashes = []
    spins = 2 * len(parent["points"]) + len(parent["extra"])

    def observe(mask, states, matrix, denominator):
        sector_sha = fingerprint(mask, states, matrix, denominator)
        assert mask == len(sector_hashes) and sector_sha == reference[mask]
        sector_hashes.append(sector_sha)
        parts = spin_flip_blocks(matrix, states, parent)
        assert sum(part.shape[0] for part in parts) == len(states)
        for parity, part in zip(PARITIES, parts, strict=True):
            assert part.shape[0] > 0
            name = f"mask-{mask}-parity-{parity:+d}"
            digest = block_fingerprint(part, mask, parity, denominator)
            sparse.save_npz(directory / (name + ".npz"), part, compressed=False)
            blocks.append(dict(name=name, mask=mask, spin_flip_parity=parity, order=part.shape[0],
                               sector_sha256=sector_sha, block_sha256=digest, denominator=denominator))

    rebuilt = verify(spec, parent, full=False, sector_observer=observe)
    assert sector_hashes == reference
    dimension = sum(b["order"] for b in blocks)
    vacuum_m0 = math.comb(len(parent["extra"]), len(parent["extra"]) // 2)
    assert dimension == rebuilt["total_dimension"] == math.comb(spins, spins // 2) - vacuum_m0
    assert len(blocks) == 2 * len(reference)
    return dict(certificate=case, spins=spins, certificate_sha256=hashlib.sha256(
                    (ROOT / (case + ".json")).read_bytes()).hexdigest(),
                parent=spec["parent"], parent_sha256=spec["parent_sha256"],
                physical_vacuum_columns_annihilated=vacuum_columns,
                vacuum_states_omitted_at_zero_magnetization=vacuum_m0,
                zero_magnetization_dimension_after_vacuum=dimension,
                direct_physical_entries_checked=rebuilt["direct_entries_checked"],
                periodic_support=rebuilt["periodic_support"], sectors_rebuilt=len(sector_hashes),
                weights=list(map(str, certificate_weights(spec, parent))), blocks=blocks)


def certify(case, record, directory):
    mask, parity = record["mask"], record["spin_flip_parity"]
    block = sparse.load_npz(directory / (record["name"] + ".npz"))
    order = record["order"]
    assert block.shape == (order, order)
    assert block_fingerprint(block, mask, parity, record["denominator"]) == record["block_sha256"]
    if order == 37037:
        assert case in MAIN and mask == 7
        proposals = [(29, 17 if case == "unrestricted" else 16)]
    else:
        # Select a regularizing shift. Only the exact residual below is used as proof.
        max_entry = max(abs(int(block.data.min())), abs(int(block.data.max())))
        power = max_entry.bit_length() + 2
        eigenvalue = eigsh(block.astype(float) / (1 << power), k=1, which="SA",
                           v0=np.random.default_rng(98).standard_normal(order),
                           tol=1e-4, return_eigenvectors=False)[0]
        if not np.isfinite(eigenvalue) or eigenvalue <= 0:
            raise ArithmeticError(f"No positive factor proposal for {case} {record['name']}")
        shift = max(4, math.ceil(-math.log2(0.67 * eigenvalue)))
        proposals = [(bits, max(shift + offset, 2*bits + (order+2).bit_length() - 60))
                     for bits, offset in ((29, 0), (29, -1), (30, 0), (30, 1), (31, 0), (31, 1))]
    for bits, shift in dict.fromkeys(proposals):
        try:
            with tempfile.TemporaryDirectory(dir=directory) as scratch:
                verdict = verify_disk_gram(block, scratch, tile=256, bits=bits, shift_bits=shift)
        except (np.linalg.LinAlgError, ArithmeticError) as exc:
            last_error = exc
            continue
        assert verdict["order"] == order and verdict["positive_definite"]
        assert verdict["positivity_recomputed"] and verdict["min_integer_margin"] > 0
        return {**record, **verdict}
    raise ArithmeticError(f"All factor proposals failed for {case} {record['name']}") from last_error


def run_worker(case, directory, name):
    command = [sys.executable, "-B", str(Path(__file__).resolve()), "--worker", name,
               "--case", case, "--scratch", str(directory)]
    subprocess.run(command, check=True)
    return json.loads((directory / (name + ".json")).read_text())


def run_complete(scratch):
    from reproduce import rational_bounds

    start = time.monotonic()
    utc_start = datetime.now(timezone.utc).isoformat()
    builds = []
    for case in CASES:
        with tempfile.TemporaryDirectory(prefix="pc98-replay-", dir=scratch) as temp:
            directory = Path(temp)
            build = run_worker(case, directory, "build")
            records = build.pop("blocks")
            proofs = [run_worker(case, directory, b["name"]) for b in records]
            assert [(p["name"], p["block_sha256"]) for p in proofs] == [
                (b["name"], b["block_sha256"]) for b in records]
            assert sum(p["order"] for p in proofs) == build["zero_magnetization_dimension_after_vacuum"]
            build["proofs"] = proofs
            builds.append(build)

    required = [p for b in builds if b["certificate"] in MAIN for p in b["proofs"]]
    all_proofs = [p for b in builds for p in b["proofs"]]
    assert len(required) == 32 and sum(p["order"] == 37037 for p in required) == 4
    assert len(all_proofs) == 76 and sum(p["order"] == 37037 for p in all_proofs) == 4
    assert all(p["min_integer_margin"] > 0 and p["positivity_recomputed"] for p in all_proofs)
    values = {b["certificate"]: tuple(map(Fraction, b["weights"])) for b in builds}
    bounds = rational_bounds(values)
    assert Fraction(bounds["unrestricted_rounded_down"]) == Fraction(612047, 10**6)
    assert Fraction(bounds["uniform_gap_at_rounded"]) == Fraction(1471133, 3061695000000)
    assert Fraction(bounds["target_ground_energy_per_spin_lower"]) == Fraction(-323, 840)
    assert Fraction(bounds["target_ground_energy_per_spin_upper"]) == Fraction(-3, 8)
    assert Fraction(bounds["target_proven_interlayer_rounded_down"]) == Fraction(26022, 10**6)
    build_peak = max(b["peak_rss_bytes"] for b in builds)
    check_peak = max(p["peak_rss_bytes"] for p in all_proofs)
    driver_peak = peak_bytes()
    return dict(started_utc=utc_start, finished_utc=datetime.now(timezone.utc).isoformat(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                platform=platform.platform(), thread_settings={k: os.environ.get(k) for k in
                ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS")},
                sector_manifest_sha256=hashlib.sha256(REFERENCE.read_bytes()).hexdigest(),
                full_positivity=True, positivity_recomputed=True, saved_positivity_reports_used=False,
                method="disk-backed tiled Gram factor; exact residual row sums for every block",
                margin_convention="min_i(R_ii - sum_{j != i} |R_ij|), R=2^grid A_permuted-Q Q^T",
                requested_20_spin_blocks=len(required), additional_blocks=len(all_proofs)-len(required),
                total_blocks=len(all_proofs), total_block_dimensions=sum(p["order"] for p in all_proofs),
                certificates=builds, rational_conclusions=bounds,
                max_reconstruction_peak_rss_bytes=build_peak, max_positivity_peak_rss_bytes=check_peak,
                driver_peak_rss_bytes=driver_peak,
                serial_processes_rss_upper_bound_bytes=driver_peak+max(build_peak, check_peak),
                elapsed_seconds=round(time.monotonic()-start, 2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, help="Existing temporary directory with 4 GB free")
    parser.add_argument("--report", type=Path, default=Path("complete-replay.local.json"))
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    parser.add_argument("--case", choices=CASES, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Python assertions must be enabled")
    if sys.platform != "darwin" and not sys.platform.startswith("linux"):
        parser.error("Peak RSS measurements require Linux or macOS")
    if args.worker:
        start = time.monotonic()
        if args.worker == "build":
            result = rebuild(args.case, args.scratch)
        else:
            build = json.loads((args.scratch / "build.json").read_text())
            assert build["certificate"] == args.case
            record, = [b for b in build["blocks"] if b["name"] == args.worker]
            result = certify(args.case, record, args.scratch)
        result.update(elapsed_seconds=round(time.monotonic()-start, 2), peak_rss_bytes=peak_bytes())
        write_json(args.scratch / (args.worker + ".json"), result)
        print(args.case, args.worker, "verified", flush=True)
        return
    report = run_complete(args.scratch)
    write_json(args.report, report)
    print(f"Verified {report['total_blocks']} blocks. Report written to {args.report}", flush=True)


if __name__ == "__main__":
    main()
