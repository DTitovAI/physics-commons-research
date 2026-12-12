"""Replay only text edits. Never run commands supplied by the log."""
import hashlib
import json
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parent
allowed = {"proof.md", "verify.py"}
files = {}
events = [json.loads(t) for t in (here/"trajectory.jsonl").read_text().splitlines()]
for event in events:
    if event["tool"] != "apply_patch":
        continue
    item = event["input"]
    if "add" in item:
        name = item["add"]
        assert name in allowed and name not in files
        files[name] = item["contents"]
    for edit in item.get("edits", []):
        name = edit["file"]
        assert name in files
        for hunk in edit["hunks"].split("@@\n"):
            if not hunk.strip():
                continue
            lines = hunk.splitlines(keepends=True)
            assert all(line[0] in " +-" for line in lines)
            old = "".join(line[1:] for line in lines if line[0] in " -")
            new = "".join(line[1:] for line in lines if line[0] in " +")
            assert files[name].count(old) == 1, (name, "ambiguous edit")
            files[name] = files[name].replace(old, new, 1)

assert set(files) == allowed
assert events[-1]["output"]["exit_code"] == 0
files["verification.txt"] = events[-1]["output"]["output"]
for path, text in sorted(files.items()):
    data = text.encode("utf-8")
    assert (root/path).read_bytes() == data, path
    print(path, hashlib.sha256(data).hexdigest(), "matches")
print(len(events), "selected events checked")
