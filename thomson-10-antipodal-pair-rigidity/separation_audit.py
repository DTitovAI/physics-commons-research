"""Cross-check of separation.py, in the same folder. Run with Python and NumPy.
Uses a second determinant filter and rational pointwise tests of the expansion.
Shares the original matrices and the box subdivision engine.
"""
from pathlib import Path
from itertools import product
import runpy
import json
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Assertions must be enabled")
root=Path(__file__).resolve().parent
s=runpy.run_path(str(root/'separation.py'))
R=s['R']
data=json.loads((root/'submission/proof.json').read_text())
piece,=[x['pieces'][2] for x in data['proofs'] if x['N']==10]
blocks=[[[F(v) for v in row] for row in M] for M in piece['F']]
P=s['polynomial'](piece)

def kernel(x,y,z):
    # Real part of (z-xy + i sqrt(det))^k, computed by complex multiplication
    # in the formal basis 1, i sqrt(det). This also works at negative det.
    d=1+2*x*y*z-x*x-y*y-z*z
    a,b=F(1),F(0)
    w=F(0)
    for M in blocks:
        w+=a*sum(c*x**i*y**j for i,row in enumerate(M) for j,c in enumerate(row))
        a,b=(z-x*y)*a-d*b,a+(z-x*y)*b
    return w

def direct(x,y,z):
    return (3*F(piece['g'])-F(piece['mu_high'])/15
        +kernel(x,y,z)+kernel(z,x,y)+kernel(y,z,x)
        +sum((kernel(F(1),t,t)+kernel(t,F(1),t)+kernel(t,t,F(1)))/8 for t in (x,y,z))
        +kernel(F(1),F(1),F(1))/24)

pts=[(F(-1),F(0),F(0)),(F(1),)*3,(F(-1),F(1),F(-1))]
pts.extend((F(j,11),F(7-2*j,17),F(3*j-2,31)) for j in range(-9,10))
for x,y,z in pts:
    assert direct(x,y,z)==sum(v*x**i*y**j*z**k for (i,j,k),v in P.items())
print('Direct kernel checks:',len(pts))

def controls(ab):
    a,b=ab
    return ((2*a,a*a),(a+b,a*b),(2*b,b*b))

def alt(B):
    # Tensor Bernstein coefficients of degree (2,2,2) for the determinant
    # times 4 R^3. Linear control stored doubled. Reject only if all negative.
    return any(4*R*(R*R-u-v-w)+x*y*z>=0
               for (x,u),(y,v),(z,w) in product(*(controls(I) for I in B)))

s['triple'].__globals__['feasible']=alt
s['triple'](piece)
print('PASS with quadratic Bernstein determinant filter.')
