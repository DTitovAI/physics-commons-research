"""Compare the shared extract with the files. Never execute logged commands."""
import json
from pathlib import Path
from hashlib import sha256

here=Path(__file__).resolve().parent
base=here.parent
events=[json.loads(x) for x in (here/"trajectory.jsonl").read_text().splitlines()]
assert events[0]["type"]=="scope"
seen=set()
required={"proof.md","certificate.md","edge.md","crosscheck.py",
          "README.md","log.md","Minimax.lean","verify.py"}
for event in events[1:]:
    assert event["tool"]=="exec_command" and event["output"]["exit_code"]==0
    if event["kind"]!="readback":continue
    name=event["file"]
    assert name in required and name not in seen
    b=event["output"]["output"].encode("utf-8")
    assert b==(base/name).read_bytes()
    print(sha256(b).hexdigest(),name)
    seen.add(name)
assert seen==required
report=json.loads((base/"lean-check.json").read_text())
assert report["exit_code"]==0 and not report["stderr"] and "sorryAx" not in report["stdout"]
assert report["sha256"]==sha256((base/"Minimax.lean").read_bytes()).hexdigest()
assert report["stdout"].count("depends on axioms")==8
assert any(e.get("kind")=="Lean" and e["output"]["output"]==report["stdout"] for e in events)
assert any(e.get("kind")=="FFT" and "Two-resolution floating-point checks passed." in e["output"]["output"] for e in events)
assert events[-1]["input"]=="python3 -I -B verify.py"
assert events[-1]["output"]["output"]==(base/"verification.txt").read_text()
print("Verified eight readbacks, local Lean evidence and both test outputs.")
