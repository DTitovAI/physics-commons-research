"""Replay the unmodified local checker on every representative and on negative controls."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from universe import ROOT, RAYS, require

def run(checker, d, entries):
    Path(d,'graphs.json').write_text(json.dumps({'graphs':entries})+'\n')
    proc = subprocess.run([sys.executable,'-I',str(checker),d],cwd=checker.parent,
                          capture_output=True,text=True,check=True)
    return json.loads(proc.stdout.splitlines()[-1])

if __name__=='__main__':
    checker = Path(sys.argv[1]).resolve(strict=True)
    table = json.loads((ROOT/'minimizers.json').read_text())
    with TemporaryDirectory() as d:
        for r in RAYS:
            gs = table[str(r)]
            for g in gs:
                answer = run(checker,d,[dict(ray=r,edges=g)])
                require(answer['valid'] is True, 'representative rejected')
            bad = [e[:] for e in gs[0]]
            bad[0][2] += 1
            answer = run(checker,d,[dict(ray=r,edges=bad)])
            require(answer['valid'] is False, 'negative control missed')
            print(r,len(gs),'representatives valid, changed-weight control rejected')
