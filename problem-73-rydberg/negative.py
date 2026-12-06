"""Run two falsification tests on temporary copies using the upstream checker."""

from pathlib import Path
from tempfile import TemporaryDirectory
import json, subprocess, sys


def main():
    checker = Path(sys.argv[1]).resolve(strict=True)
    source = Path(__file__).resolve().parent / "submission" / "certificate.json"
    doc = json.loads(source.read_bytes())
    with TemporaryDirectory() as td:

        def rejection(name, expected):
            (Path(td) / "certificate.json").write_text(
                json.dumps(doc, separators=(",", ":")) + "\n"
            )
            out = subprocess.run(
                [sys.executable, "-I", str(checker), td],
                check=True,
                capture_output=True,
                text=True,
            )
            verdict = json.loads(out.stdout.splitlines()[-1])
            if verdict["valid"] or expected not in verdict["message"]:
                raise RuntimeError(verdict)
            print(name, "rejected", verdict["message"])

        doc["bound"][0] += 1
        rejection("Bound increased by one numerator unit", "terminal")
        doc["bound"][0] -= 1
        grams = doc["cells"][0]["drift"][0]["grams"]
        grams.pop()
        rejection("One Gram block removed", "drift")


if __name__ == "__main__":
    main()
