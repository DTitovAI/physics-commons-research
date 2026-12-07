"""Fresh exact replay. Optionally compare a second implementation and run negative controls."""

import argparse, hashlib, json, sys, subprocess, tempfile
from pathlib import Path

HOME = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--full",
    action="store_true",
    help="also use NumPy, check 2% directly and run negative controls",
)
parser.add_argument("--save", type=Path, help="directory for individual JSON results")
parser.add_argument(
    "--certificate", type=Path, default=HOME / "submission" / "certificate.json"
)
args = parser.parse_args()
if args.save:
    args.save.mkdir(parents=True, exist_ok=True)


def run(name, tool, *argv, positive=True):
    p = subprocess.run(
        [sys.executable, "-I", "-B", str(HOME / tool), *map(str, argv)],
        stdout=subprocess.PIPE,
        check=False,
    )
    if p.returncode != (0 if positive else 1):
        raise RuntimeError(name + " unexpected exit code " + str(p.returncode))
    out = json.loads(p.stdout)
    if out.get("positive", out.get("matched")) is not positive:
        raise RuntimeError(name + " wrong polarity")
    if args.save:
        (args.save / (name + ".json")).write_bytes(p.stdout)
    print(
        name,
        "verified" if positive else "rejected as expected",
        *(
            [out.get("exact_margin", out.get("minimum_coefficient"))]
            if "exact_margin" in out or "minimum_coefficient" in out
            else []
        ),
        flush=True,
    )
    return out


def same(a, b):
    for k in (
        "assignments",
        "minimum_integer",
        "replacement",
        "exact_margin",
        "positive",
    ):
        if a[k] != b[k]:
            raise ValueError("inconsistent " + k)


cert = args.certificate.resolve()
print("SHA-256", hashlib.sha256(cert.read_bytes()).hexdigest(), flush=True)
rep = run("orbit", "audit.py", cert, "297/5000")
with tempfile.TemporaryDirectory() as d:
    path = Path(d) / "audit.json"
    path.write_text(json.dumps(rep))
    region = run("simplex", "region.py", path)
    print(
        "positive coefficients",
        region["coefficient_count"],
        "visibility starting at",
        region["visibility_min"],
        flush=True,
    )
    run("born", "born.py")
    run("linear", "linear/check.py")
    if args.full:
        same(rep, run("tensor", "verify.py", cert))
        run("target", "verify.py", cert, "1/50")
        uniform = Path(d) / "uniform.json"
        x = json.loads(cert.read_bytes())
        x["replacement"] = "1"
        uniform.write_text(json.dumps(x))
        same(
            run("uniform-orbit", "audit.py", uniform, "0", positive=False),
            run("uniform-tensor", "verify.py", uniform, positive=False),
        )
        invalid = Path(d) / "zero.json"
        invalid.write_text(
            json.dumps(
                dict(
                    replacement="59/2500",
                    pair=[0] * 4096,
                    star=[0] * 4096,
                    two=[[0] * 1024],
                    conditional={"0": [[0] * 256]},
                )
            )
        )
        zero = run("zero-orbit", "audit.py", invalid, "0", positive=False)
        same(zero, run("zero-tensor", "verify.py", invalid, positive=False))
        if zero["exact_margin"] != "0":
            raise ValueError("zero witness has nonzero margin")
print("PASS")
