"""Negative controls. Usage: python3 -B controls.py /path/to/check.py /path/to/replay"""
import json,subprocess,sys,tempfile
from pathlib import Path
from replay import serialize
from verify_graph import DEFAULT, analyze, require

def main():
    checker,binary = (Path(f).resolve() for f in sys.argv[1:])
    for case in ("orientation","compensated window","compensated shift","net winding"):
        d=json.loads(DEFAULT.read_text())
        l=d["links"][0]
        if case=="orientation":
            l["orientation"]*=-1
        elif case=="compensated window":
            l["return"]=[t-2**47 for t in l["return"]]
            nxt=d["links"][1]
            nxt["return"]=[t+2**47 for t in nxt["return"]]
        else:
            l["shift"][1]+=1
            if case=="compensated shift":
                d["links"][1]["shift"][1]-=1
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp)/"transport.json").write_text(json.dumps(d,separators=(",",":"))+"\n")
            result=subprocess.run([sys.executable,"-I",str(checker),tmp],
                                  text=True,capture_output=True,timeout=120)
            verdict=json.loads(result.stdout.splitlines()[-1])
            require(verdict["valid"] is False and "link 0:" in verdict["message"],"unexpected upstream response")
        if case=="net winding":
            try:
                analyze(d)
            except ValueError as exc:
                require(str(exc)=="displacement","wrong graph failure")
                reason="graph displacement"
            else:
                raise RuntimeError("changed winding missed")
        else:
            # These edits preserve all combinatorial paths and displacements.
            trial=subprocess.run([str(binary)],input=serialize(d),
                                 text=True,capture_output=True,timeout=120)
            require(trial.returncode==1 and "FAIL link=0" in trial.stderr,"unexpected independent response")
            reason=trial.stderr.strip()
        print(case, "| upstream:",verdict["message"],"| independent:",reason)

if __name__=="__main__":
    main()
