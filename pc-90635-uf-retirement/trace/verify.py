"""Read the two local records as data. Do not execute any logged commands."""
import ast
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
BASE = HERE.parent


def require(ok, name):
    if not ok:
        raise ValueError(name)


def read(path):
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]


def tool_pairs():
    events = read(HERE / "session.jsonl")
    times = [v["timestamp"] for v in events]
    require(len(events) == 176 and sorted(times) == times, "order or event count")
    require(times[0] == "2026-12-23T07:41:06.435Z", "start")
    require(times[-1] == "2026-12-23T08:01:13.157Z", "end")
    inputs, outputs, requested = {}, {}, [0, 0]
    for t, v in zip(times, events):
        p = v["payload"]
        tag = p["call_id"]
        require(v["type"] == "response_item", "record type")
        require(re.fullmatch(r"T\d{3}", tag), "alias")
        n = int(tag[1:])
        stem = "function_call" if n == 33 else "custom_tool_call"
        is_output = "output" in p
        require(p["type"] == stem + ("_output" if is_output else ""), tag)
        if "2026-12-23T07:42:49" <= t < "2026-12-23T07:52:15":
            requested[int(is_output)] += 1
        if is_output:
            require(n in inputs and n not in outputs, tag)
            outputs[n] = p["output"]
        else:
            require(n not in inputs, tag)
            inputs[n] = p["arguments" if n == 33 else "input"]
    require(list(inputs) == list(range(19, 107)) and inputs.keys() == outputs.keys(), "pairs")
    require(requested == [39, 40], "window")
    print("88 ordered call/output pairs. Requested seconds contain 39 calls and 40 returns.")
    return inputs, outputs


def literal(s):
    # Each of these writes used one raw template and a here-document newline.
    mark = chr(96)
    block = s.split("String.raw" + mark, 1)[1].split(mark + ")", 1)[0]
    require(mark not in block and "$" + "{" not in block, "expected plain template")
    return block + "\n"


def patched(before, logged):
    # T096 used a normal JS template. Undo the doubled backslashes in the
    # Python fragment, then extract only pairs of string constants from its
    # replacement expressions. Never evaluate the fragment or its calls.
    fragment = logged.split("<<'PY'\n", 1)[1].split("\nPY\n", 1)[0]
    fragment = fragment.replace("\\\\", "\\")
    edits = []
    for statement in ast.parse(fragment).body:
        if not (isinstance(statement, ast.Assign) and len(statement.targets) == 1
                and isinstance(statement.targets[0], ast.Name) and statement.targets[0].id == "s"):
            continue
        node, group = statement.value, []
        while isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "replace":
            require(len(node.args) == 2 and not node.keywords, "replace arguments")
            require(all(isinstance(arg, ast.Constant) and isinstance(arg.value, str)
                        for arg in node.args), "string pair")
            group.append(tuple(arg.value for arg in node.args))
            node = node.func.value
        edits.extend(reversed(group))
    require(len(edits) == 9, "edits")
    for old, new in edits:
        require(old in before, "replacement not found")
        before = before.replace(old, new)
    return before


def main():
    calls, results = tool_pairs()
    snapshots = {(row["step"], obj["path"]): obj for row in read(BASE / "trace.jsonl")
                 for obj in row["artifacts"]}

    def match(step, name, text, file=None):
        item = snapshots[step, name]
        digest = hashlib.sha256(text.encode()).hexdigest()
        require(text == item["text"] and digest == item["sha256"], step + " " + name)
        if file:
            require(text.encode() == (BASE / file).read_bytes(), file)
        print(step, name, digest)

    match("derivation", "work/shortcut.md", literal(calls[71]))
    code = literal(calls[80])
    match("diagnostics", "pc-90635/check.py", code)
    initial = results[80][-1]["text"]
    match("diagnostics", "pc-90635/checks.txt", initial)
    match("proof", "pc-90635/proof.md", literal(calls[82]) + literal(calls[83]), "proof.md")
    match("path check", "pc-90635/check.py", patched(code, calls[96]), "check.py")
    tail = results[96][-1]["text"].splitlines(keepends=True)[:4]
    require(tail[:2] == initial.splitlines(keepends=True)[-3:-1], "overlap")
    match("path check", "pc-90635/checks.txt",
          "".join(initial.splitlines(keepends=True)[:-3] + tail), "checks.txt")
    match("review", "pc-90635/review.md", literal(calls[104]), "review.md")
    print("All seven comparisons passed.")


if __name__ == "__main__":
    main()
