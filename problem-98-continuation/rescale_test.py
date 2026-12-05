"""Check an exact countervector to extrapolating a single fixed local cell."""
from pathlib import Path
from fractions import Fraction as F
import argparse,gzip,json
import numpy as np
from scipy.sparse.linalg import eigsh
from quadratic import enable,expanded_atoms
from certificate import add,quantize
from fusion import LocalPencil,exact_quadratic


def pencil(record):
    g=F(record['rational_certificate']['g']);base={};slope={}
    for op,w,poly in zip(record['operators'],quantize(record,g),
                         expanded_atoms(record['points'],record['extra'],record['operators'])):
        for k,v in poly.items():
            add(base,k,w*v)
            if op[0]=='p':
                add(slope,k,w*v/g)
    return g,LocalPencil(base,slope)


def checked(g,op,mask,vec):
    states,(a,b)=op.matrices(mask)
    assert len(states)==len(vec)
    for matrix in (a,b):
        assert int(np.diff(matrix.indptr).max())*int(abs(matrix.data).max())<2**62
    x=F(exact_quadratic(a,vec),op.den[0])
    y=F(exact_quadratic(b,vec),op.den[1])
    assert x>0 and y<0
    root=g-x/y
    assert g<root<F(63,100)
    return dict(base=str(g),mask=mask,dimension=len(states),root=str(root),
                decimal=float(root),expectation_base_unnormalized=str(x),
                expectation_slope_unnormalized=str(y),target_energy_sign='negative')


def search(record,path):
    g,op=pencil(record)
    trial=F(607,1000);rng=np.random.default_rng(239)
    for mask in sorted(range(1<<len(op.passive)),key=lambda m:(m.bit_count(),m)):
        state,(a,b)=op.matrices(mask)
        operator=a.astype(float)/op.den[0]+float(trial-g)*(b.astype(float)/op.den[1])
        val,arr=eigsh(operator,k=1,which='SA',v0=rng.standard_normal(len(state)),tol=2e-7)
        if val[0]>=0:continue
        vec=np.rint(arr[:,0]*8192/max(abs(arr[:,0]))).astype(np.int64)
        data=checked(g,op,mask,vec);data['coefficients']=vec.tolist()
        path.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
        return {k:v for k,v in data.items() if k!='coefficients'}
    raise ArithmeticError('No obstruction found on the selected affine path')


def replay(record,path):
    g,op=pencil(record)
    stored=json.loads(gzip.decompress(path.read_bytes()))
    vec=np.asarray(stored.pop('coefficients'),dtype=np.int64)
    result=checked(g,op,stored['mask'],vec)
    assert result==stored
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cell',type=Path);p.add_argument('witness',type=Path)
    p.add_argument('--search',action='store_true');args=p.parse_args();enable()
    f=search if args.search else replay
    print(json.dumps(f(json.loads(args.cell.read_text()),args.witness),indent=2))
