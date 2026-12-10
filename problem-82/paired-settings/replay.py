"""Run the exact certificates and optionally the official checker on two controls."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def replay(checker=None):
    base=Path(__file__).resolve().parent
    events=[]

    def run(args,label):
        started=datetime.now(timezone.utc).isoformat()
        completed=subprocess.run([sys.executable,*map(str,args)],cwd=base,
                                 text=True,capture_output=True,check=True)
        result=json.loads(completed.stdout)
        events.append({"started_utc":started,"finished_utc":datetime.now(timezone.utc).isoformat(),
                       "command":label,"exit_code":completed.returncode,"stdout":result})
        return result

    for case,high,low,eff in [("xy","1","0","twothirds"),
                              ("complex","9/10","0","twothirds"),
                              ("complex","1","9/10","twothirds"),
                              ("xy","1/4","0","ch"),("complex","1/4","0","ch")]:
        args=["-B","verify_interval.py",case,high,"--low",low,"--efficiency",eff]
        run(args,"python3 "+" ".join(args))
    for script in ("verify_neighborhood.py","certificate.py"):
        run(["-B",script],"python3 -B "+script)
    with TemporaryDirectory() as directory:
        for variant in ([],["--secondary"]):
            control_dir=Path(directory)/("secondary" if variant else "calibration")
            positive=run(["-B","control.py",control_dir,*variant],
                         "python3 -B control.py CONTROL "+" ".join(variant))
            if checker is not None:
                official=run(["-I",checker,control_dir],"python3 -I PACKAGE/task/check.py CONTROL")
                assert official["valid"] and official["score"]==0
                assert official["target_gap"]==positive["rational_gap_at_66_percent"]
                events[-1]["checker_sha256"]=hashlib.sha256(checker.read_bytes()).hexdigest()
                events[-1]["authored_witness_sha256"]=hashlib.sha256(
                    (control_dir/"witness.json").read_bytes()).hexdigest()
    return {"python":sys.version.split()[0],"events":events}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--checker",type=Path)
    parser.add_argument("--save",action="store_true")
    args=parser.parse_args()
    report=replay(args.checker.resolve() if args.checker else None)
    if args.save:
        path=Path(__file__).with_name("verification.json")
        path.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({"commands":len(report["events"]),"all_passed":True,
                      "official_controls":sum("checker_sha256" in e for e in report["events"])}))
