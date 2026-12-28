"""Exact regression checks for the identities, not a verifier of the compactness argument."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run without optimization")

def direct(R,u,a,z,k):
    # Trace the ambient tensors in an orthonormal plane spanning
    # an angular direction and a mixture with radial component sqrt(1-z^2).
    p=-k + (1-z*z)*k-z*z*k
    f=6*a*R/(1+2*R*R)
    ft=6*a*u*(1-2*R*R)/(1+2*R*R)**2
    div=f*u/R + (1-z*z)*ft+z*z*f*u/R
    return 2*div-f*f*z*z-p*p

def split(R,u,a,z,k):
    psi=3*R*R/(1+2*R*R)
    dpsi=6*R/(1+2*R*R)**2
    normal=4*a*psi*(2*u-a*psi)*z*z/R**2
    tilt=4*a*u*dpsi*(1-z*z)/R
    return normal+tilt-4*k*k*z**4

def avg_sphere(poly):
    # x=cos(v). Input is a polynomial in x^2.
    return sum(F(c,2*j+1) for j,c in enumerate(poly))

def avg_meridian(poly):
    from math import comb
    return sum(F(c*comb(2*j,j),4**j) for j,c in enumerate(poly))

a=F(1,20)
count=0
for R,z in product(map(F,('1/8','1/2','7/8','1','9/8','2','10','100')), [F(j,16) for j in range(-16,17)]):
    psi=3*R*R/(1+2*R*R)
    for u,k in [(a,a*psi*(2-psi)/R),(F(1),F(0)),(a,F(0))]:
        test=direct(R,u,a,z,k)
        assert test==split(R,u,a,z,k) and test>=0
        assert (test==0)==(R==1 and abs(z)==1 and k==a)
        count+=1
print("plane traces, sign and equality at rational samples",count)

# Integrate the Legendre perturbation h=(3*x^2-1)/2 two ways.
e1=avg_sphere([0,9,-9])                      # |grad h|^2
e2=6*avg_sphere([F(1,4),F(-6,4),F(9,4)])    # h*(-Delta h)
assert e1==e2==F(6,5)
assert avg_sphere([F(-1,2),F(3,2)])==0
print("coefficient of eta*epsilon in -D/(16*pi)",e1)
p=avg_meridian([1,-1])
q=avg_sphere([1,-1])/2
assert p-q==F(1,6)
print("derivatives of twice polar distance and sqrt(pi area), in units of 2*pi",p,q)
print("difference",p-q)
# Negative controls. Omitting angular variation in the weight, using
# f/2 at equality, or replacing the meridian average by the area
# average must change the corresponding strict or equality conclusion.
assert avg_sphere([-3,9])==0
assert (4*a*a-a*a-4*a*a)<0
assert avg_meridian([1,-1])!=avg_sphere([1,-1])
print("three sensitivity checks passed")
