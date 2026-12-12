"""Check selected Codex evidence against the published texts without executing log entries."""
from pathlib import Path
from hashlib import sha256
import json

folder=Path(__file__).resolve().parent
root=folder.parent
events=[json.loads(s) for s in (folder/"trajectory.jsonl").read_text().splitlines()]
assert events[0]["type"]=="scope" and events[-1]["tool"]=="exec_command"
expected={"proof.md","verify.py"}
if (root/"Flux.lean").exists():expected.add("Flux.lean")
else:expected.update({"Gap.lean","threshold.md"})
seen=set()
for row in events[1:]:
    if row["tool"]!="exec_command" or row.get("kind")!="readback":continue
    name=row["file"]
    assert name in expected and name not in seen
    assert row["output"]["exit_code"]==0
    data=row["output"]["output"].encode("utf-8")
    assert data==(root/name).read_bytes()
    print(sha256(data).hexdigest(),name)
    seen.add(name)
assert seen==expected
lean=next(event for event in events if event.get("kind")=="local Lean")
report=json.loads((root/"lean-check.json").read_bytes())
assert lean["output"]["exit_code"]==report["exit_code"]==0
assert lean["output"]["output"]==report["stdout"] and not report["stderr"]
assert report["sha256"]==sha256((root/next(x for x in seen if x.endswith(".lean"))).read_bytes()).hexdigest()
assert "sorryAx" not in report["stdout"]
assert events[-1]["input"]=="python3 -I -B verify.py"
assert events[-1]["output"]["exit_code"]==0 and events[-1]["output"]["output"]==(root/"verification.txt").read_text()
print("Verified",len(seen),"texts, local Lean evidence and saved Python output.")
