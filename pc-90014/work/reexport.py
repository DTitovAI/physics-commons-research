"""Reconstruct the submission using just the frozen, unrounded optimizer output."""
from pathlib import Path
import sys,tempfile,numpy as np,hashlib
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import grid
if __name__=='__main__':
    if not __debug__:raise RuntimeError('do not use -O')
    x=np.array([float.fromhex(w) for w in (here.parent/'trace/final-vector.txt').read_text().split()])
    assert x.size==8000 and np.isfinite(x).all()
    with tempfile.TemporaryDirectory() as d:
        a,b=Path(d)/'vector.npy',Path(d)/'export.json'
        np.save(a,x)
        grid.export(a,b)
        assert b.read_bytes()==(here.parent/'submission/protocol.json').read_bytes()
        print('Frozen-vector export matches, sha256',hashlib.sha256(b.read_bytes()).hexdigest())
