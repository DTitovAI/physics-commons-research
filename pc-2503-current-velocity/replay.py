"""Reconstruct file events in memory. No execution of recorded commands."""
from pathlib import Path
from hashlib import sha256
import json

base = Path(__file__).resolve().parent
state = {}
events = 0


def verify(ok, message):
    if not ok:
        raise ValueError(message)


def file_hash(text):
    return sha256(text.encode("utf-8")).hexdigest()


for name in ("trace.jsonl", "revision.jsonl"):
    stamp = ""
    for row in (base / name).read_text(encoding="utf-8").splitlines():
        event = json.loads(row)
        verify(stamp <= event["utc"] and event["utc"].endswith("Z"), name)
        stamp = event["utc"]
        op, data = event["operation"], event["input"]
        if op == "pinned base":
            pinned = {k: file_hash(v) for k, v in state.items()}
            pinned["trace.jsonl"] = sha256((base/"trace.jsonl").read_bytes()).hexdigest()
            verify(pinned == event["output"], "base mismatch")
            continue
        if op not in ("write", "append", "replace"):
            continue
        file = Path(data["path"]).name
        verify(file and file not in (".", ".."), "bad file")
        if op == "write":
            verify(file not in state, file)
            state[file] = data["text"]
        elif op == "append":
            state[file] += data["text"]
        else:
            for old, new in data["changes"]:
                verify(state[file].count(old) == 1, file)
                state[file] = state[file].replace(old, new)
        verify(file_hash(state[file]) == event["output"].split()[0], file)
        events += 1
for file, value in state.items():
    verify((base/file).read_bytes() == value.encode("utf-8"), file)
extras = {p.name for p in base.iterdir() if p.is_file() and not p.name.startswith(".")}
verify(extras == set(state) | {"trace.jsonl", "revision.jsonl"}, "inventory")
print("File events:", events, "matched files:", len(state))
print("Both technical records agree with the original hashes and the revised files.")
