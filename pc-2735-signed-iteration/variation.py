"""Regression test only. Compare a physical contour variation with a log-strip integral."""
import sys
from pathlib import Path
from decimal import Decimal
from unittest.mock import patch
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import polygon as pol
from flint import arb as R

if not __debug__:
    raise RuntimeError("Enable assertions")
base=Path('center.txt').read_text()
obs=[(.094,.24),(.53,1.17),(1.82,.65),(3.03,1.94)]
a=2/3
def deform(t):
    """Move every non-tip vertex in height at speed equal to its tabulated width."""
    rows=[]
    for row in base.splitlines():
        u,h,v=row.split()
        rows.append(' '.join([u,str(Decimal(h)+Decimal(v)*t),v]))
    return '\n'.join(rows)
def values(t,dz):
    # Evaluate 9 A(X) off the moving polygon. No kernel from signed.cpp is used.
    with patch.object(Path,'read_text',return_value=deform(t)):
        pol.load()
    V,p=pol.potential(*pol.verts[0],0)
    out=[]
    for d,z in obs:
        x,y=pol.polar(R(d)/3,(-(R(z)+dz)/3).exp())
        U,_=pol.potential(x,y)
        out.append(R('4.5')*(U-V-p*(x*x+y*y-1)))
    return out
def difference(u,v,step):
    return np.array([float((x-y)/(2*step)) for x,y in zip(u,v)])
def kernel(s,y):
    return 2*(np.sinh(s/2)**2+np.sin(y/2)**2)
def integrals(n):
    # Differentiate H by differentiating the polar equation of a chord.
    D,H,V=np.vstack([[0.,0.,0.],np.loadtxt('center.txt')]).T
    D*=np.pi
    x,b=np.polynomial.legendre.leggauss(n)
    dx=np.diff(D)[:,None]/2
    y=D[:-1,None]+dx*(x+1)
    left=np.sin((D[1:,None]-y)/3)*np.exp(H[:-1,None]/3)
    right=np.sin((y-D[:-1,None])/3)*np.exp(H[1:,None]/3)
    s=3*np.log((left+right)/np.sin(2*dx/3))
    speed=(left*V[:-1,None]+right*V[1:,None])/(left+right)
    E=b*dx*np.exp(-a*s)
    P=np.sinh(s)/kernel(s,y)
    out=[]
    for d,z in obs:
        L=np.log(kernel(s,y))-.5*(np.log(kernel(z-s,d-y))+np.log(kernel(z-s,d+y)))
        Q=-np.expm1(-a*z)/a
        # Integrate the first-cell log singularity in the diagonal analytically.
        fix=2*D[1]*(np.log(D[1])-1)-np.sum(2*b*dx[0,0]*np.log(y[0]))
        out.append([(E*(L+z-Q*(1+P))*speed).sum(),
                    (E*(L-Q*P)*speed).sum(),(E*(L+z)).sum()+fix])
    return np.array(out).T
t=Decimal('0.00001')
step=R(str(t))
source=difference(values(t,0),values(-t,0),step)
dz=difference(values(0,step),values(0,-step),step)
W=-dz-a*np.array([float(x) for x in values(0,0)])
correct,omitted,diag=integrals(36)
assert np.max(abs(correct-integrals(20)[0]))<2e-11
assert np.max(abs(source-correct))<2e-10
assert np.min(abs(source-omitted))>1e-5
assert np.max(abs(W-diag))<5e-10
print("d, z, contour source derivative, full integral, truncated integral, diagonal discrepancy")
for pair,f,c,r,b in zip(obs,source,correct,omitted,W-diag):
    print(*(f'{v:.10g}' for v in (*pair,f,c,r,b)))
print("Both derivatives agree within the diagnostic tolerances. Truncation fails all four tests.")
