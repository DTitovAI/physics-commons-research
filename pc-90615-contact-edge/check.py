"""Compile in a temporary directory and require all exact decisions to pass."""

import os
from pathlib import Path
import subprocess
import tempfile

root = Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as tmp:
    program = Path(tmp) / "certificate"
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            str(root / "edge.cpp"),
            "-o",
            str(program),
        ],
        check=True,
    )
    subprocess.run([str(program)], check=True)
print("finite checks passed")
