"""Independent checks for the spherical comparison. Bounds are rational.
The last check uses a finite angular matrix and is only diagnostic.
"""
from fractions import Fraction as F
import numpy as np
e=F(1,10)
t=e/2
# Unit vector omega_z chi has squared norm 1/3.
# F0 on the l=1 sector with J_z=1/2 has matrix [[0,sqrt(2)],[sqrt(2),-1]].
G00=F(-1,-2)
assert G00==F(1,2)
lead=t*t*G00/3
error=t*t/3*(2*t)/(1-2*t)
lower=(1-e)*(lead-error)-t*t/18
assert lower==F(11,72000)
print('R=1, epsilon=1/10, loss lower bound',lower)
for l in range(1,101):
    a=l*(l+1)
    # The m=0 diagonal of the inverse in the two-state block.
    assert F(-1,-a)-F(1,2*(1+a))==F(a+2,2*a*(1+a))
print('100 exact positive weights. Dipole', (F(1,2)-F(1,6))/12)
# Basis Y_{l,0} spin up and Y_{l,1} spin down, J_z=1/2.
def matrices(n):
    modes=[(l,m) for l in range(n+1) for m in range(min(l+1,2))]
    A=np.zeros((len(modes),)*2)
    X=np.zeros_like(A)
    for j,(l,m) in enumerate(modes):
        A[j,j]=-m
        if m:
            A[j-1,j]=A[j,j-1]=np.sqrt(l*(l+1))
        if l<n:
            i=modes.index((l+1,m))
            X[i,j]=X[j,i]=np.sqrt(((l+1)**2-m*m)/((2*l+1)*(2*l+3)))
    return A,X
def loss(e,n):
    A,X=matrices(n)
    z=np.linalg.eigvalsh(A+e*X/2)
    x=e+z[np.argmin(np.abs(z))]
    return e-e*e/2-e*e/72-x+x*x/2
print('Finite angular check at epsilon 1/10, cutoffs 5, 12, 28')
for n in [5,12,28]:
    d=loss(.1,n)
    print(n,format(d,'.11g'))
    assert d>float(lower)
print('epsilon, loss/epsilon^2 at cutoff 12')
for b in (.02,.01,.005,.0025,.00125):
    w=loss(b,12)/b**2
    print(b,format(w,'.10g'))
    assert abs(w-1/36)<.05*b
