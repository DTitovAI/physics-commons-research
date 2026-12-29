"""Algebraic checks of the damping and reversal arguments; no compactness claim."""
from fractions import Fraction as Q
from itertools import product
from math import prod

# Azimuthal flow V = f(r) e_theta. Use formal series (finite exact coefficients).
# f = sum a_j r^(2j+1). L f = f''+f'/r-f/r^2.
# Lf=q^2 f, omega=f'+f/r, psi'=-f. Nonzero b enters pressure as eps q^2 b.z.
n=0
for q in [Q(j,8) for j in range(9)]:
    A=[Q(1)]
    for j in range(1,26):
        A.append(A[-1]*q*q/(4*j*(j+1)))
    for j in range(1,len(A)):
        omega_coeff=(2*j+2)*A[j]
        domega=2*j*omega_coeff
        assert ((2*j+1)**2-1)*A[j]==q*q*A[j-1]
        assert domega+q*q*(-A[j-1])==0
        if q: assert domega-q*q*(-A[j-1])!=0
        n+=1
print("swirl: exact coefficient tests for diffusion and slope",n)

# For a prescribed solenoidal first jet and second-derivative curl data,
# eliminate pressure gradient by momentum, then compare the rotated identities.
n=0
for j in range(1,1001):
    a,b,c,x,y,h,k,l,m=[Q((j*i*i+2*i)%19-9,5) for i in range(1,10)]
    eps=Q(j%17+1,17)
    q=Q(j%11,10)
    W=c-b
    # velocity (x,y), force towards (h,k), gradient curl (l,m)
    px=-eps*m-(x*a+y*b)-eps*q*q*(x-h)
    py=eps*l-(x*c-y*a)-eps*q*q*(y-k)
    assert -(py+x*b-y*a)==-eps*(l-q*q*(y-k))+W*x
    assert px+x*a+y*c==-eps*(m+q*q*(x-h))+W*y
    assert 2*(-a*a-b*c)+2*a*a+b*b+c*c==W*W
    n+=1
print("rotated pressure and head tests",n)

# Positive physical pairing is normalized to one. Extra nonconstant profiles cost >0.
n=0
for N in range(1,9):
    for flips in product([Q(1),Q(101,100),Q(2)], repeat=N):
        ratio=Q((-1)**N,1)/prod(flips)
        assert ratio<=1 and (N%2==0 or ratio<0)
        n+=1
print("nonempty reversal products, including unit magnitude",n)
# Negative control with attenuation going inwards.
assert 1/(Q(1,2)*Q(1,2))>1
# Power constraint is not exclusion of every positive reduction.
P=Q(10)
cost=Q(6)
assert Q(4,5)*P>=cost and Q(1,5)*P<cost
print("negative controls: smaller inner speeds evade the sign argument")
# Dimensionless coefficient in the extra block estimate including its cutoffs.
n=0
for H in range(2,90):
    R=2**H
    for j in range(H+1):
        d=min(j,H-j)
        T=Q(2**d,32)
        assert 2**j*T/R**2<=Q(1,32*R)<=Q(1,2**d)
        n+=1
print("drag in weak curl test",n)
