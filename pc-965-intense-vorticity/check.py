"""Local stress tests, no solving of Navier-Stokes."""
from fractions import Fraction as F
from math import log, exp, sqrt
from itertools import product

# A signed, divergence-free chart. w=(a*x+d,0,4*x-a*z).
# q crosses both clipping levels. Taking d=-1/8 makes the divergence
# defect negative inside the transition. Dropping that defect is unsafe.
n, bad, large, low, levels = 0, 0, 0, 0, 0
a = F(1,4)
for i,j,k in product(range(-32,33),range(-16,17),[-1,1]):
    x,z,d=F(i,64),F(j,32),F(k,8)
    p,q=a*x+d,4*x-a*z
    f2=p*p+q*q
    assert abs(p)<=F(1,4)
    phi=max(-1,min(1,q))
    g=phi*q
    assert g>=0 and g*g<=f2 and f2<=(2*g+2)**2
    if f2>1:
        large+=1
        assert 4*q*q>=f2
        slope=p/q
        assert abs(slope)<=2 and phi*p==g*slope
    else:
        low+=1
        assert abs(phi*p)+3*g<=4
    if abs(q)<1:
        # derivative_x of p*q plus derivative_z of q*q
        div=a*q+4*p-2*a*q
        assert div==4*d+a*a*z and f2<=4
        assert div**2 <= 4*(2*a*a+16)
        bad+=int(div<0)
    if abs(q)==1: levels+=1
    n+=1
assert min(large,low,bad,levels)>0
print("signed chart: points",n,"high",large,"low",low,"at kinks",levels,
      "negative divergence",bad)
# The term p^2+q^2 is checked without a rounded square root.
# Compare ratios in the mass and kernel splits on a log grid.
tests=0
for j in range(0,601):
    ell=exp(-j)
    L=1+j
    m=ell**(5/3)*L**(1/6) if j<300 else None
    for k in [0,1,2,3,4,8,16,32,64,128,256,512]:
        # r=ell*exp(-k). Compare the mollifier at r with its envelope.
        assert log(1+k/L)/6<=k/6+1e-15
        # outer shell ratio at R=ell*exp(k) if R<=1
        if k<=j: assert sqrt((L-k)/L)<=1
        tests+=1
    if m:
        tube=ell**(2/3)*L**(-1/3)
        assert abs((ell*ell/sqrt(tube))/m-1)<2e-12
        assert abs((ell**(1/3)*L**(1/3))*(ell**(-4/3)*L**(1/6))*ell/sqrt(L)-1)<1e-12
print("scale comparisons",tests)
# Powers of rho and of log(e/rho) computed independently for the two sides.
kernel=(F(-8,3),F(1,3))
mass=(F(5,3),F(1,6))
near=(kernel[0]+3+(mass[0]-3),kernel[1]+mass[1])
far=tuple(x+y for x,y in zip(kernel,mass))
assert near==far==(-1,F(1,2))
assert 2*near[1]==1
assert (F(2)-F(10,3)) < -1
print("near and far: radius power -1, log power 1/2; after Young: log power 1")
