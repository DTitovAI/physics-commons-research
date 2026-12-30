"""Reproduce the local sign proof and exact scalar consistency checks."""
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import os
def verify():
    # Degree <= 11. Checking 12 distinct integers proves the identity.
    for x in range(2,14):
        q=x*x-3
        val=der=0
        for c in [-11,28,-5,-40,15,12,9]:
            der=x*der+val
            val=x*val+c
        z=81*(der*q-6*x*val)*(x+1)**2-448*x*q**5
        rhs=0
        for c in [112,2576,25536,143703,509217,1195815,1919049,2141829,1637139,776429,171091]:
            rhs=rhs*(x-2)+c
        assert z==4*(3-x)*rhs
    k2=F(7,13122)**2/2
    assert 2*(F(112,729)/32/18)**2==k2
    assert ((F(1,48)-F(74,4000))*F(11,2))**2>18**2*3*k2
    assert 4*48*91>106**2
    assert (F(3,20)**2/2-F(3,20)**4/24)**2>9**2*3*k2
    assert ((F(1,5)-F(1,5)**3/6)*(F(3,5)-F(3,5)**3/6)/18)**2>10*k2
    # Algebraic consistency samples for (7), without imposing
    # equality of the two squared projections.
    for i in range(2,9):
        x=F(i+8,8)
        for j in range(2,9):
            y=F(j+17,8)
            for l in range(8):
                d=F(l,7)
                def N(r): return r**2*(r-3)+d*(r+1)
                def T2(r): return r*(r**2-d)
                def diff(g): return (g(y)-g(x))/(y-x)
                m=(y+x)/2
                v=(y-x)**2/4
                t=m*m-v
                D=t-2*m+1
                M=(t+d)**2-4*d*m*m
                H=3*m*m-6*m+d+v
                E=m*m*(m-3)+d*(m+1)+3*(m-1)*v
                assert D/2*diff(lambda r:N(r)*(r*r+d)/(r*r-d))==D*(H/2+d+2*d*d*(1-d-D)/M)
                assert D/2*diff(lambda r:N(r)/((r*r-d)*(r-1)))==1-2*m*d*D/M
                assert diff(lambda r:N(r)**2/T2(r))==3*m*m-12*m+9+v+d*(3+1/t)-4*d*((1+d)*(t+d)-4*d*m)/M
                assert diff(lambda r:N(r)**2)/(4*diff(T2))==E*H/(2*(3*m*m+v-d))
    print("392 exact checks of four divided differences passed")
    print("Polynomial identity and scalar margins passed",flush=True)
    with TemporaryDirectory() as tmp:
        exe=str(Path(tmp)/"check")
        for flags in ([],["-DSECOND_COVER"]):
            print("Cover",1+len(flags),flush=True)
            run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-fno-fast-math",
                 "-ffp-contract=off",*flags,"check.cpp","-o",exe],check=True)
            run([exe],check=True)
if __name__=="__main__":
    assert __debug__
    verify()
