"""Quantitative contact check. Run with a path to the pinned #12139 verify.py.
Uses its interval basis, inverse bounds, error radii and inputs. Only the
new local slack bound is tested here. This is not a second implementation
of the full earlier certificate. Python 3, standard library.
"""
from pathlib import Path
from hashlib import sha256
from importlib.util import spec_from_file_location, module_from_spec
from functools import lru_cache
import sys

file=Path(sys.argv[1])
if not __debug__ or sha256(file.read_bytes()).hexdigest()!='a3699bf107317e08387bfe7b5621c36ee619114e99e5582465f9fdbca12638df':
    raise ValueError('Pass the exact published verify.py from #12139 without optimization')
sys.argv.append('--audit')
spec=spec_from_file_location('prior_contact',file)
v=module_from_spec(spec)
spec.loader.exec_module(v)
B=v.B
assert B==10**60 and v.GRID==32
args=v.system()
v.product_tests(*args)
H=v.colmap(args[-1])
tables=v.tables(*args[:-1],H)
@lru_cache(None)
def inputs(t,T):
    return v.inputs(0,t,T)
leaves=[0,0]
record=[None,None]

# Real side only. Do not use the affine-jet simplification. For a cell
# away from 1 use the lower interval value, or Taylor at the midpoint.
def cover(t,T,l,h,d=0):
    if d>36:
        raise ArithmeticError('unresolved leaf',t,T,l,h)
    p=inputs(t,T)
    if v.norm_ok(p,H):
        m=v.project(row,p[4])
        def gap(lo,hi,j):
            s=v.I(lo,hi)
            return v.WV(p,s,j)-v.pv(m,s-mid,j)
        if touch:
            lower=gap(l,h,2).l
        else:
            lower=gap(l,h,0).l
            if lower<threshold:
                a=(l+h)//2
                rad=v.I(0,h-a)
                z=gap(a,a,0)+gap(a,a,1)*v.span(h-a)+gap(l,h,2)*(rad*rad/2)
                lower=max(lower,z.l)
        if lower>=threshold:
            leaves[touch]+=1
            if record[touch] is None or record[touch]>lower:
                record[touch]=lower
            return
    u=(t+T)//2
    w=(l+h)//2
    if T-t>64*(h-l):
        cover(t,u,l,h,d+1)
        cover(u,T,l,h,d+1)
    else:
        cover(t,T,l,w,d+1)
        cover(t,T,w,h,d+1)

threshold=B//10**10
for j in range(4*v.GRID):
    lo,hi,mid,touch=v.loc(j)
    assert lo==j*B//64 and hi==(j+1)*B//64 and touch==(62<=j<66)
    v.ERR=v.error_constants(j)
    row=tables[j//2][0]
    cover(11*B,12*B,lo,hi)
assert all(x>=threshold for x in record)
print('Boxes for weighted value and contact second derivative:',*leaves)
print('Minimum accepted integer endpoints in units of 1e-60:',*record)
print('Both >= 1e-10, so R(s) >= 1e-12 (s-1)^2 on [0,2], t in [11,12].')
