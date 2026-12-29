"""Compare the proof writes with five retained snapshots. Offline, read-only."""
import ast
import json
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")

root = Path(__file__).resolve().parent
original = root.parent
snapshots = [json.loads(line) for line in (original / "trace.jsonl").read_bytes().splitlines()]
raw = (root / "session.jsonl").read_bytes()
manifest = json.loads((root / "manifest.json").read_bytes())
assert sha256(raw).hexdigest() == manifest["session_sha256"]
events = [json.loads(line) for line in raw.splitlines()]
assert len(events) == manifest["events"] == 48

calls = {}
paired = []
for number, (call, result) in enumerate(zip(events[::2], events[1::2]), 1):
    assert call["call_id"] == result["call_id"] == f"pc91257-{number:02d}"
    assert call["type"] == "tool_call" and result["type"] == "tool_result"
    assert call["tool"] == result["tool"]
    calls[number] = call["text"]
    pair = dict(call_utc=call["source_utc"], tool=call["tool"], call=call["text"],
                result_utc=result["source_utc"], output=result["text"])
    paired.append(json.dumps(pair, ensure_ascii=False, separators=(",", ":")) + "\n")
assert sha256("".join(paired).encode()).hexdigest() == manifest["sources"][0]["sha256"]


def check_snapshot(line, doc):
    assert doc == snapshots[line - 1]["artifacts"][0]["text"]
    print(f"Earlier log line {line:2d} matches", sha256(doc.encode()).hexdigest())


def apply_edits(number, doc):
    """Parse just literal string replacements. Never execute a recorded command."""
    src = calls[number].split("a=p.read_text()", 1)[1].split("p.write_text(a)", 1)[0]
    # The original shell snippets were inside JavaScript template literals.
    for line in src.replace("\\\\", "\\").splitlines():
        expr = "a" + line if line.startswith(".") else line.split("a=", 1)[1]
        node = ast.parse(expr, mode="eval").body
        pairs = []
        while isinstance(node, ast.Call):
            assert node.func.attr == "replace" and len(node.args) == 2
            pairs.append(tuple(ast.literal_eval(arg) for arg in node.args))
            node = node.func.value
        assert isinstance(node, ast.Name) and node.id == "a" and pairs
        for before, after in reversed(pairs):
            assert before in doc
            doc = doc.replace(before, after)
    return doc


doc = ""
for number, line in [(9, 2), (11, 3), (13, 4)]:
    doc += calls[number].split("String.raw" + chr(96), 1)[1].split(chr(96), 1)[0] + "\n"
    check_snapshot(line, doc)
for number, line in [(19, 6), (21, 24)]:
    doc = apply_edits(number, doc)
    check_snapshot(line, doc)
assert doc.encode() == (original / "proof.md").read_bytes()
print("The last version matches proof.md byte for byte.")
