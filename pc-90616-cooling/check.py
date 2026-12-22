"""Rebuild and execute the two integer certificates without modifying the source tree."""
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import os
src = Path(__file__).resolve().parent
with TemporaryDirectory() as tmp:
    for stem in ("bounds","jump"):
        exe = Path(tmp)/stem
        run([os.environ.get("CXX","c++"),"-std=c++17","-O3",str(src/(stem+".cpp")),"-o",str(exe)],check=True)
        run([str(exe)],check=True)
print("All tests passed.")
