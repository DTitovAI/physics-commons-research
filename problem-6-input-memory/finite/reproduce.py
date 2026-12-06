"""Replay the graph calculations or verify the stored reports and exact witnesses."""

import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def run(command):
    return subprocess.run(command, cwd=HERE, stdout=subprocess.PIPE, check=True).stdout


def compare(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label} differs from the archived result")
    print(f"OK {label} {hashlib.sha256(actual).hexdigest()}", flush=True)


def small_counts(data):
    # The only platform-sensitive entries are diagnostic floating-point maxima
    # and the illustrative optimizer chosen in case of a tie.
    return b"\n".join(line.split(b" max_facet=")[0] for line in data.splitlines())


def select_segment(data, start, stop):
    """Select the recorded counters and witnesses on one 10,000-row segment."""
    output = []
    for line in data.splitlines():
        cols = line.split()
        if cols[0] == b"segment" and int(cols[1]) == start and int(cols[2]) == stop:
            output.append(line)
        if cols[0] == b"candidate" and start <= int(cols[1]) < stop:
            output.append(line)
    if sum(line.startswith(b"segment ") for line in output) != 1:
        raise ValueError(f"Missing or ambiguous interval {start}..{stop}")
    return b"\n".join(output)


def run_scans(args, tmp):
    for name in ("allroots", "joint", "scan"):
        subprocess.run(
            [args.cxx, "-O3", "-std=c++17", "-pthread", HERE / f"{name}.cpp", "-o", tmp / name],
            check=True,
        )
    small = run([tmp / "allroots", "8"])
    compare(small_counts(small), small_counts((HERE / "through8.txt").read_bytes()), "1-8 counts")

    def compute(tool, n, *limits):
        table = args.tables / f"vncorbits{n + 1}.g6"
        return run([tmp / tool, str(n), table, str(args.jobs), *map(str, limits)])

    for n, file in [(9, "nine"), (10, "ten")]:
        compare(compute("scan", n), (HERE / f"{file}.txt").read_bytes(), f"fixed {n}")
        compare(compute("joint", n), (HERE / f"joint{n}.txt").read_bytes(), f"joint {n}")
    compare(compute("scan", 11, 0, 10000), (HERE / "prefix11.txt").read_bytes(), "fixed 11 prefix")

    if args.mode == "sample":
        for start in (0, 610000, 1270000):
            stop = min(1274068, start + 10000)
            batch = start // 100000 * 100000
            recorded = (HERE / "segments" / f"rows-{batch}.txt").read_bytes()
            fresh = compute("joint", 11, start, stop)
            compare(
                select_segment(fresh, start, stop),
                select_segment(recorded, start, stop),
                f"joint 11 sample [{start},{stop})",
            )
        print("Sample complete. Use full to rerun every eleven-input graph.")
        return
    for start in range(0, 1274068, 100000):
        stop = min(start + 100000, 1274068)
        recorded = (HERE / "segments" / f"rows-{start}.txt").read_bytes()
        compare(compute("joint", 11, start, stop), recorded, f"joint 11 [{start},{stop})")
    print("Full graph replay complete.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", type=Path, help="Directory of uncompressed graph6 tables")
    parser.add_argument("mode", choices=("reports", "sample", "full"), default="reports", nargs="?")
    parser.add_argument("--jobs", type=int, default=4, choices=range(1, 33))
    parser.add_argument("--cxx", default="c++")
    args = parser.parse_args()
    args.tables = args.tables.resolve()
    report = run([sys.executable, "-I", "replay.py", args.tables])
    compare(report, (HERE / "verification.json").read_bytes(), "table hashes, coverage, witnesses")
    if args.mode == "reports":
        print("Archived reports verified. The C++ searches were skipped.")
        return
    with TemporaryDirectory() as work:
        run_scans(args, Path(work))


if __name__ == "__main__":
    main()
