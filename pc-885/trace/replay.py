"""Replay the recorded PC-885 edits in memory against the original public Git objects."""
import hashlib
import json
import re
from pathlib import Path

# Git blob IDs returned by GitHub for pc-885 at this public commit.
SOURCE_COMMIT = "717b8d417fd70f3e32e0cb03cc1926e81030eca8"
EXPECTED = {
    "pc-885/Budget.lean": "4af7ffadd6996353b6562f8e75aadec26f089afd",
    "pc-885/README.md": "e4302a640452fe0cf85fc13510960494d5803cd8",
    "pc-885/lean-check.txt": "03fe9d00edb69ea2a6496fd8dada3fc7caecc566",
    "pc-885/log.md": "f58c9cd3cd97b3a753b2a3d55b8641d975bba1c2",
    "pc-885/proof.md": "56017da203b20410b8ff02d793fcecab3ec87c36",
    "pc-885/verify.py": "e8ee4f1c2be4d9769dd15238cbc33b7bc1c1e1f9"
}

def git_blob(text):
    data = text.encode("utf-8")
    return hashlib.sha1(f"blob {len(data)}".encode() + bytes([0]) + data).hexdigest()

def apply_edit(files, change):
    path = change["file"]
    if path not in EXPECTED:
        raise ValueError(f"Unexpected destination {path}")
    if change["op"] == "replace":
        if files[path].count(change["old"]) != 1:
            raise ValueError(f"String replacement did not match once in {path}")
        files[path] = files[path].replace(change["old"], change["new"])
        return
    script = change["hunks"].splitlines()
    if change["op"] == "add":
        if path in files or any(not line.startswith("+") for line in script):
            raise ValueError(f"Invalid file creation {path}")
        files[path] = "\n".join(line[1:] for line in script) + "\n"
        return
    if change["op"] != "update":
        raise ValueError("Unknown patch operation")
    lines = files[path].splitlines()
    cursor = 0
    for hunk in re.split(r"^@@[^\n]*(?:\n|$)", change["hunks"], flags=re.MULTILINE):
        if not hunk:
            continue
        ops = [line for line in hunk.splitlines() if line != "*** End of File"]
        if any(not line or line[0] not in " +-" for line in ops):
            raise ValueError(f"Invalid patch hunk in {path}")
        before = [line[1:] for line in ops if line[0] in " -"]
        after = [line[1:] for line in ops if line[0] in " +"]
        try:
            start = next(i for i in range(cursor, len(lines) - len(before) + 1)
                         if lines[i:i + len(before)] == before)
        except StopIteration:
            raise ValueError(f"Original context missing in {path}") from None
        lines[start:start + len(before)] = after
        cursor = start + len(after)
    files[path] = "\n".join(lines) + "\n"

def main():
    records = [json.loads(line) for line in Path(__file__).with_name("trajectory.jsonl").read_text().splitlines()]
    files = {}
    prior_start = ""
    for row in records:
        if not prior_start < row["called_utc"] <= row["returned_utc"]:
            raise ValueError("Timestamps are out of order")
        prior_start = row["called_utc"]
        if row["tool"] == "apply_patch":
            updated = dict(files)
            try:
                for change in row["input"]:
                    apply_edit(updated, change)
            except ValueError:
                if row["output"]["applied"]:
                    raise
            else:
                if not row["output"]["applied"]:
                    raise ValueError("A recorded failed patch unexpectedly matched")
                files = updated
        elif row["tool"] == "exec_command":
            item = row["input"]
            if isinstance(item, dict) and item.get("op") == "replace":
                apply_edit(files, item)
            if item == "cat pc-885/lean-check.txt":
                files["pc-885/lean-check.txt"] = row["output"]["stdout"]
    if set(files) != set(EXPECTED):
        raise ValueError("Missing files in replay")
    for name, content in sorted(files.items()):
        digest = git_blob(content)
        if digest != EXPECTED[name]:
            raise ValueError(f"{name} differs from the public commit: {digest}")
        print(digest, name)
    print(f"{len(records)} events. {len(files)} files match {SOURCE_COMMIT}.")

if __name__ == "__main__":
    main()
