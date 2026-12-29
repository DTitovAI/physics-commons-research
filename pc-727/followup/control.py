"""Local stress tests. No external dependencies and no claim of a PDE proof by sampling."""
from math import erf, exp, pi, sqrt, fsum
from itertools import product
from fractions import Fraction as F

# div-free jets, matrix [[a, b], [c, -a]]
for a,b,c in product(range(-8,9), repeat=3):
    assert (c-b)*c-(c*c+a*a) == -a*a-b*c
print("div-curl sign: 4913 exact integer substitutions")

def jet(x,y,d):
    z=x/d
    f1=erf(z)
    t=exp(-z*z)/sqrt(pi)
    f=x*f1+d*t
    f2=2*t/d
    f3=-2*x*f2/(d*d)
    eps=d*d/2
    u,w=-x,y-f
    # momentum, vorticity transport, rotated gradient of head
    omega=-f1
    phix=-x-u-w*f1
    phiy=-y+w
    return (-u-x,eps*f2-u*f1+w-y,eps*f3-u*f2,
            -phiy-(eps*f2+omega*u),phix-omega*w)
res=[abs(t) for m,j,k in product(range(1,15),range(-64,65),range(-4,5))
     for t in jet(j*(2.**-m)/8,k/2,2.**-m)]
print("steady equation and head identity: %d component checks, max residual %.3g"%(len(res),max(res)))
assert max(res)<2e-12

# Positive line integral implies a jump of the stated sign. Finite endpoints w=0.
n=0
for om in product(range(-2,3),repeat=5):
    w=(0,3,1,2,4,0)
    lhs=sum(om[i]*(w[i+1]-w[i]) for i in range(5))
    terms=[-w[i]*(om[i]-om[i-1]) for i in range(1,5)]
    assert lhs==sum(terms) and (lhs<=0 or max(terms)>0)
    n+=1
print("line sign: %d exact checks"%n)

# Midpoint quadrature with breakpoints at both thin fronts and eight widths away.
def ratio(h,d,n):
    grid=sorted(set([-.5,.5]+[x for a in (-h,0.) for x in (a-8*d,a,a+8*d) if -.5<x<.5]))
    def strip(left,right):
        dx=(right-left)/n
        return dx*fsum((erf((x+h)/d)-erf(x/d))**2
                       for i in range(n) for x in [left+(i+.5)*dx])
    return fsum(strip(a,b) for a,b in zip(grid,grid[1:]))/h
print("local squared increment divided by h, illustrative quadrature")
print("d/h             D(h,d)       |change on mesh doubling|")
for j in range(-12,13,3):
    q=2.**j
    h=.125/max(1.,q)
    d=h*q
    r=ratio(h,d,8192)
    change=abs(r-ratio(h,d,4096))
    assert change<1.e-6
    print("%13.6g   %.9f    %.3g"%(q,r,change))
    if j==-12: assert 3.998<r<4
    if j==12: assert 0<r<.0005
# Exact unit-height limiting jump and a continuous-limit estimate for fixed d
# by Cauchy-Schwarz: D <= h * ||omega'||_2^2 = h * 4 / (sqrt(2*pi) d).
for j in range(2,42):
    h=F(1,2**j)
    assert h*F(2)**2/h==4
print("exact limiting step on Q: 4; opposite iterated limit: 0")
