"""Reproduce two negative controls for the official checker and one for upper.py."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

root=Path(__file__).resolve().parent
verifier=Path(sys.argv[1]).resolve()
doc=json.loads((root/"submission"/"certificate.json").read_text())
with TemporaryDirectory() as name:
    folder=Path(name)
    def reject(test):
        (folder/"certificate.json").write_text(json.dumps(doc,separators=(",",":"))+"\n")
        child=subprocess.run([sys.executable,"-I",str(verifier),name],capture_output=True,text=True,timeout=610)
        rv=json.loads(child.stdout)
        if rv["valid"] is not False or test not in rv["message"]:
            raise RuntimeError(rv)
        print(test,"rejected as expected")
    old=doc["margin"]
    doc["margin"]=[1,1]
    reject("terminal")
    doc["margin"]=old
    # For a proof made of real squares, increasing a square forces negative drift slack.
    t=doc["cells"][0]["drift"][0]
    t["weight"]=[10**10,1]
    reject("cell 1 drift")
with TemporaryDirectory() as name:
    folder=Path(name)
    (folder/"angles.txt").write_text("0\n"*2048)
    pulse=folder/"upper.py"
    pulse.write_bytes((root/"upper.py").read_bytes())
    child=subprocess.run([sys.executable,"-I",str(pulse)],capture_output=True,text=True,timeout=120)
    if child.returncode==0 or "upper-bound check failed" not in child.stderr:
        raise RuntimeError("unexpected response to zero phases")
    print("All-zero phase sequence rejected as expected")
