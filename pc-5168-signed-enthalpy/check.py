"""Exact tests of the physical-vacuum layers, slopes and comparison formula."""
from fractions import Fraction as F
from itertools import product
if not __debug__:
    raise ValueError("Enable assertions")

count=0
for g,s,h,D,j in product([F(7,5),F(2),F(3),F(5)],[-3,F(-1,7),0,F(2,5)],
                          [F(1,1000),17],[F(1,11),F(4)],[F(0),F(7,5)]):
    for sign in (-1,1):
        for i in range(21):
            y=F(i,20)
            B=-h*D*y*(1-y)**2
            bx=-sign*h*((1-y)**2-2*y*(1-y))
            acceleration=sign*h*(1-y)
            E=acceleration+bx
            assert E==3*sign*h*y*(1-y)
            assert E*E*D<=9*h*abs(B)
            dh=-g*s*h
            dB=-(dh*D+h*j*D)*y*(1-y)**2
            assert dB==(j-g*s)*B
            assert dB>=-(j+g*max(0,-s))*abs(B)
            count+=1
print("Signed collar identities and bounds",count)

cnt=0
for g in (2,3,5):
    for r,d,w,u,B0 in product([F(0),F(1,7),F(2)],[F(0),F(2,3),F(2)],
                               [-1,0,3],[-3,0,1],[F(0),F(-5)]):
        if r and B0:continue
        B=g*r**(g-1)/(g-1)+B0
        p=d**g
        pr=r**g
        H=p/(g-1)
        J=H-B*d+pr
        D=d*(u-w)**2/2+J
        assert J>=0
        assert (D==0)==(d==r and d*u==r*w)
        Q=u*(d*u*u/2+H+p)-w*(d*u*u+p)+(w*w*F(1,2)-B)*d*u+w*pr
        assert Q==u*D+(u-w)*(p-pr)
        if not B0:
            assert p-pr-(g-1)*B*(d-r)==(g-1)*J
            B2=g*d**(g-1)/(g-1)
            D2=r*(w-u)**2/2+pr/(g-1)-B2*r+p
            assert D+D2==((B2-u*u*F(1,2))-(B-w*w*F(1,2)))*(d-r)+(u-w)*(d*u-r*w)
        cnt+=1
print("Relative flux, zero set, symmetrization",cnt)

# Sharp clock computation for gamma=3, q=1.
# beta = (sqrt(2)-1)/2 and 3 beta < 1.
assert F(5,3)**2>2
for n in range(2001):
    y=F(n,2000)
    a=y*(1-y)/(1+y*y)
    assert (2*a+1)**2<=2
print("Cubic law, sampled clock inequality",2001)

for theta in [F(1,10),F(1,2),F(1),F(3),F(12)]:
    a=(1+theta)/2
    b=(1-theta)/2
    for i in range(81):
        P=F(31,13)
        S=P*F(i,80)
        assert -P*(a*P+b*S)<=-min(1,a)*P**2
print("Two-family slope checks",405)
# Integrate x^2 on each half of the unit cell.
assert 2*F(1,2)**3/3==F(1,12)
print("Unit cell, midpoint step versus ramp, symmetric cost 1/12")
