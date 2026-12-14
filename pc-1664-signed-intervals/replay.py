"""Check the signed interval development records in memory with Python 3.10+."""
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent


def replay(name, count):
    contents = {}
    rows = [json.loads(line) for line in (HERE / name).read_text(encoding="utf-8").splitlines()]
    assert len(rows) == count
    last = None
    for event in rows:
        assert event["utc"].endswith("Z")
        t = datetime.fromisoformat(event["utc"][:-1] + "+00:00")
        assert last is None or last <= t
        last = t
        op, args = event["operation"], event["input"]
        if op not in {"write", "append", "replace"}:
            continue
        key = args["path"]
        assert re.fullmatch(r"pc-1664/[A-Za-z0-9][A-Za-z0-9._-]+", key)
        if op == "write":
            assert key not in contents
            contents[key] = args["text"]
        elif op == "append":
            contents[key] += args["text"]
        else:
            for old, new in args["changes"]:
                assert contents[key].count(old) == 1
                contents[key] = contents[key].replace(old, new)
        b = contents[key].encode("utf-8")
        assert event["output"] == f"{sha256(b).hexdigest()} {len(b)} bytes", key
    print(name, len(rows), "entries,", len(contents), "files")
    return rows, contents


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    _, first = replay("derivation.jsonl", 43)
    events, revised = replay("actions.jsonl", 39)
    assert len(first) == 16 and len(revised) == 11
    assert sha256(first["pc-1664/manuscript.md"].encode()).hexdigest() == events[0]["input"]["draft_sha256"]
    for path, text in revised.items():
        assert text.encode() == (HERE / Path(path).name).read_bytes(), path
    print("Draft handoff and all revised file contents match.")
