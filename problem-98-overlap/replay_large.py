"""Rebuild and verify the four order-37,037 blocks in isolated, measured processes."""
import argparse
import hashlib
import json
import platform
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import scipy
from scipy import sparse

from bounded_gram import verify_disk_gram

ROOT = Path(__file__).resolve().parent
CASES = ("unrestricted", "target-energy")
ORDER = 37037
PARITIES = (1, -1)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def peak_bytes():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(rss if sys.platform == "darwin" else rss * 1024)


def block_fingerprint(block, mask, parity, denominator):
    matrix = block.copy().tocsr()
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    matrix.sort_indices()
    h = hashlib.sha256(b"Physics Commons 98 signed spin-flip block v1\0")
    for part in ([mask, parity, denominator, *matrix.shape], matrix.indptr,
                 matrix.indices, matrix.data):
        canonical = np.asarray(part, dtype=">i8")
        h.update(len(canonical).to_bytes(8, "big"))
        h.update(canonical.tobytes())
    return h.hexdigest()


def build(case, directory):
    from reproduce import enable, fingerprint, load_json, verify
    from verify_mixed import spin_flip_blocks
    enable()
    spec = load_json(ROOT / (case + ".json"))
    parent_path = ROOT / spec["parent"]
    assert hashlib.sha256(parent_path.read_bytes()).hexdigest() == spec["parent_sha256"]
    parent = load_json(parent_path)
    assert 2 * len(parent["points"]) + len(parent["extra"]) == 20
    expected = load_json(ROOT / "matrix-fingerprints.json")[case]
    sectors, blocks = [], []
    def observe(mask, states, matrix, denominator):
        sector_sha = fingerprint(mask, states, matrix, denominator)
        assert sector_sha == expected[mask]
        sectors.append(sector_sha)
        if matrix.shape[0] != 2 * ORDER:
            return
        assert mask == 7
        for parity, part in zip(PARITIES, spin_flip_blocks(matrix, states, parent), strict=True):
            assert part.shape == (ORDER, ORDER)
            digest = block_fingerprint(part, mask, parity, denominator)
            sparse.save_npz(directory / f"block-{parity}.npz", part, compressed=False)
            blocks.append(dict(certificate=case, mask=mask, sector_sha256=sector_sha,
                               spin_flip_parity=parity, block_sha256=digest,
                               denominator=denominator, order=ORDER))
    report = verify(spec, parent, full=False, sector_observer=observe)
    assert sectors == expected and report["total_dimension"] == 184754
    assert [b["spin_flip_parity"] for b in blocks] == list(PARITIES)
    return dict(certificate=case, sectors_rebuilt=len(sectors), blocks=blocks)


def check(case, parity, directory, tile):
    built = json.loads((directory / "build.json").read_text())
    record, = [b for b in built["blocks"] if b["spin_flip_parity"] == parity]
    assert record["certificate"] == case
    block = sparse.load_npz(directory / f"block-{parity}.npz")
    assert block.shape == (ORDER, ORDER)
    assert block_fingerprint(block, record["mask"], parity, record["denominator"]) == record["block_sha256"]
    with tempfile.TemporaryDirectory(dir=directory) as factor_dir:
        # Fixed proposal shifts for these two input spectra. The exact
        # residual against the original unshifted matrix decides acceptance.
        shift_bits = {"unrestricted": 17, "target-energy": 16}[case]
        verdict = verify_disk_gram(block, factor_dir, tile=tile, shift_bits=shift_bits)
    return {**record, **verdict}


def run_worker(task, case, directory, tile, parity=None):
    args = [sys.executable, "-B", str(Path(__file__).resolve()), "--worker", task,
            "--case", case, "--scratch", str(directory), "--tile", str(tile)]
    if parity is not None:
        args.extend(["--parity", str(parity)])
    subprocess.run(args, check=True)
    name = "build" if task == "build" else f"proof-{parity}"
    return json.loads((directory / (name + ".json")).read_text())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scratch", type=Path, help="parent of temporary files (at least 4 GB free)")
    p.add_argument("--report", type=Path)
    p.add_argument("--tile", type=int, default=256, choices=range(16, 513), metavar="16..512")
    p.add_argument("--worker", choices=("build", "check"), help=argparse.SUPPRESS)
    p.add_argument("--case", choices=CASES, help=argparse.SUPPRESS)
    p.add_argument("--parity", type=int, choices=PARITIES, help=argparse.SUPPRESS)
    args = p.parse_args()
    assert __debug__, "Run with assertions enabled"
    if not (sys.platform.startswith("linux") or sys.platform == "darwin"):
        p.error("peak RSS reporting currently supports Linux and macOS")
    start = time.monotonic()
    if args.worker:
        assert args.case is not None and args.scratch is not None
        if args.worker == "build":
            result = build(args.case, args.scratch)
            name = "build"
        else:
            assert args.parity in PARITIES
            result = check(args.case, args.parity, args.scratch, args.tile)
            name = f"proof-{args.parity}"
        result.update(peak_rss_bytes=peak_bytes(), elapsed_seconds=round(time.monotonic()-start, 2))
        write_json(args.scratch / (name + ".json"), result)
        print(json.dumps(result, separators=(",", ":")), flush=True)
        return
    builds, proofs = [], []
    for case in CASES:
        with tempfile.TemporaryDirectory(dir=args.scratch, prefix="dimer-gram-") as temp:
            path = Path(temp)
            builds.append(run_worker("build", case, path, args.tile))
            for parity in PARITIES:
                proofs.append(run_worker("check", case, path, args.tile, parity))
    assert len(proofs) == 4 and all(row["positive_definite"] for row in proofs)
    driver_peak = peak_bytes()
    worker_peak = max(x["peak_rss_bytes"] for x in builds + proofs)
    result = dict(scope="two order-37037 spin-flip blocks of each 20-spin certificate",
                  positivity_recomputed=True, all_four_positive_definite=True,
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  platform=platform.platform(), machine=platform.machine(), tile=args.tile,
                  builds=builds, proofs=proofs, driver_peak_rss_bytes=driver_peak,
                  max_worker_peak_rss_bytes=worker_peak,
                  serial_processes_rss_upper_bound_bytes=driver_peak + worker_peak,
                  elapsed_seconds=round(time.monotonic()-start, 2))
    if args.report:
        write_json(args.report, result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
