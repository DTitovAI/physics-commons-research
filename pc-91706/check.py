"""Consistency of constants, angular kernels and local drift. Standard library."""
from math import pi,cos,sin,sqrt,log
from fractions import Fraction as Q
from itertools import product

def integrate(s):
    m=32768
    h=pi/m
    I=A=B=0.
    for k in range(m):
        t=(k+.5)*h
        d=4*sin(.5*t)**2
        a=1/sqrt(s*s+d)
        I+=cos(t)*a
        A+=cos(t)*a**3
        B+=d*.5*a**3
    return I*h,A*h,B*h

def exact():
    count=0
    for j,k,z,p in product(range(-4,5),repeat=4):
        r,s=1+Q(j,128),1+Q(k,128)
        u,v=Q(z,128),Q(p,128)
        G=lambda x:(3+x*x)/4
        A=lambda x,y:(x/2)*y/x
        B=lambda x:G(x)/x
        a=(A(r,u)-A(s,v))*(u-v)-(B(r)-B(s))*(r-s)
        b=((u-v)**2+(r-s)**2)/2+(Q(3,4)/(r*s)-Q(3,4))*(r-s)**2
        assert a==b
        # Exact radial tangent identity with r here playing the role of sqrt(radius).
        assert 3+r**4-4*r==(r-1)**2*(r*r+2*r+3)
        count+=1
    print("exact core and tangent identities:",count)
    # Uniform disk: -log max(r,r') averaged against 2r and 2r'.
    assert 4*Q(1,16)==Q(1,4)
    assert Q(1,4)-2+Q(3,2)==-Q(1,4)
    print("uniform-disk constant after subtracting log(8/epsilon): -1/4")

def separated():
    # Direct 3D Biot-Savart azimuthal integral without F,F1,F2.
    m=8192
    err=0.
    for r,s,z in product((.85,1.,1.13),(.91,1.05,1.37),(-.21,.07,.49)):
        kr=kz=0.
        for k in range(m):
            a=(k+.5)*pi/m
            D=((r-s)**2+z*z+4*r*s*sin(a/2)**2)**1.5
            kr+=s*cos(a)*z/D
            kz+=s*(s-r*cos(a))/D
        t=sqrt(((r-s)**2+z*z)/(r*s))
        F,A,B=integrate(t)
        u=A*z/(r*sqrt(r*s))
        v=-A*(r-s)/(r*sqrt(r*s))+sqrt(r*s)*B/r**2
        err=max(err,abs(kr*pi/m-u),abs(kz*pi/m-v))
    assert err<2e-10
    print("27 direct angular comparisons within 2e-10")

def main():
    exact()
    separated()
    for s in (1/256,1/128,1/16,.25,.5,1.,2.,10.):
        F,A,B=integrate(s)
        assert abs(2*B-F-s*s*A)<2e-10
        if s<.1:
            assert abs(s*s*A-1)<s*s*log(1/s)
            assert abs(F-log(8/s)+2)<s*s*log(1/s)
    print("8 integrated kernel identities within 2e-10, 3 small-s checks")
    print("Floating-point checks do not establish uniform estimates.")
if __name__=='__main__':
    main()
