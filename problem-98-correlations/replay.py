"""Rebuild the signed matrices, recompute all positivity tests and compare their fingerprints."""

from pathlib import Path
import vacuum
import sys, argparse, subprocess, json
from results import HERE, CASES, audit, read, derive


def identities(report):
    return sorted(
        (
            b["mask"],
            b["parity"],
            b["dimension"],
            b["sector_sha256"],
            b["sha256"],
            b["denominator"],
        )
        for b in report["blocks"]
    )


def run(root, output, scratch, names):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert output.resolve() != root.resolve()
    output.mkdir(exist_ok=True, parents=True)
    verified = {}
    for name in names:
        vacuum.check(name)
        p = root / name
        archive = read(p / "proof.json")
        audit(name, p, archive)
        fresh = output / (name + ".json")
        print("Recomputing", name, flush=True)
        tile = "384" if name in ("nine", "paired", "energy") else "256"
        subprocess.run(
            [
                sys.executable,
                "-B",
                str(root / "verify.py"),
                str(p),
                str(fresh),
                "--scratch",
                str(scratch),
                "--tile",
                tile,
            ],
            check=True,
        )
        record = read(fresh)
        assert identities(record) == identities(archive)
        verified[name] = audit(name, p, record)
        print(
            "Recomputed all positivity checks for",
            name,
            "blocks",
            len(record["blocks"]),
            "peak RSS bytes",
            record["peak_rss_bytes"],
            flush=True,
        )
    if set(names) == set(CASES):
        print(json.dumps(derive(verified), default=str, indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("output", type=Path)
    ap.add_argument("--scratch", type=Path, default=Path("/tmp"))
    ap.add_argument("--only", choices=sorted(CASES), nargs="+")
    a = ap.parse_args()
    run(HERE, a.output, a.scratch, a.only or list(CASES))
