"""Rerun the exact verifications and compare or save their results."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import algebra
import family
import fourier_audit as audit
import verify

HERE = Path(__file__).resolve().parent


def run():
    if not __debug__:
        raise RuntimeError("Run with standard Python assertions enabled")
    return {"global_bounds":[verify.verify(c) for c in verify.CASES],
            "algebraic_values":[algebra.run(c) for c in verify.CASES],
            "interpolation_checks":[audit.four(),audit.elementary_five()]+[audit.five(c) for c in verify.CASES],
            "parameter_family":family.uniform()}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--save",action="store_true",help="save the regenerated exact output")
    parser.add_argument("--official",type=Path,help="path to the original project's checker")
    args=parser.parse_args()
    results=run()
    path=HERE/"verification.json"
    if args.save:
        path.write_text(json.dumps(results,indent=2,sort_keys=True)+"\n")
    else:
        assert json.loads(path.read_text())==results,"saved proof output differs"
    if args.official:
        check=subprocess.run([sys.executable,"-I",str(args.official.resolve()),str(HERE/"submission")],
                             check=True,text=True,capture_output=True)
        official=json.loads(check.stdout.strip().splitlines()[-1])
        assert official==json.loads((HERE/"check_output.txt").read_text())
        assert official["valid"] and official["milestone"]=="L4" and official["score"]==100
        print("Official six-target certificate:",official["level"],official["milestone"],official["score"])
    print("Exact mathematical checks passed.")
    print("Global sublevel terminals:",sum(sum(x["terminals"].values()) for x in results["global_bounds"]))
    print("Parametric terminals:",sum(results["parameter_family"]["totals"].values()))
    print("Sharp root isolations:",[x["sharp_root_interval"] for x in results["algebraic_values"]])
    print("SHA-256 of verification.json:",hashlib.sha256(path.read_bytes()).hexdigest())
