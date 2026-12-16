"""Independent one-dimensional level count with two free tangential directions."""
import math
from math import sqrt,pi,sin,cos,atan,atan2,tanh

def step(a,b):
    # a >= b. Integrate the arcsine average after s=cos(theta)^2.
    if a<=0:
        return 0.
    if b>=0:
        return (a-b)**2/(32*pi)
    t=atan(sqrt(a/(-b)))
    c=(a+b)/2
    d=(a-b)/2
    avg=2/pi*((c*c+d*d/2)*t+c*d*sin(2*t)+d*d*sin(4*t)/8)
    return (a*a-2*avg)/(8*pi)

def count(E,a,b,L):
    # Number below or at E by Sturm oscillation from the left endpoint.
    if E<=-a:
        return 0
    k=sqrt(2*(E+a))
    turns,phase=divmod(k*L,pi)
    if E<=-b:
        decay=sqrt(max(0,-2*(E+b)))
        f=L if decay==0 else tanh(decay*L)/decay
        return int(turns)+(phase+atan(k*f)>=pi)
    p=sqrt(2*(E+b))
    out=atan2(p*sin(phase),k*cos(phase))+p*L
    return int(turns)+math.floor(out/pi)

def energy(a,b,L):
    if a<=0:
        return 0.
    levels=[]
    for j in range(1,count(0,a,b,L)+1):
        lo,hi=-a,0.
        for _ in range(55):
            E=(lo+hi)/2
            if count(E,a,b,L)<j:
                lo=E
            else:
                hi=E
        levels.append(hi**2)
    return -math.fsum(levels)/(2*pi)

def excess(a,b,L):
    return energy(a,b,L)-(energy(a,a,L)+energy(b,b,L))/2

if __name__=="__main__":
    for a,b in [(2.,1.),(1.,0.),(2.,-.7),(1.,-8.),(1.,1.),(-1.,-2.)]:
        s=step(a,b)
        vals=[excess(a,b,L) for L in [80,320,1280]]
        print("depths",a,b,"coefficient %.9f"%s,"box excess",*(("%.9f"%v) for v in vals))
        assert abs(vals[-1]-s)<1.e-6
    assert abs(4*pi*step(2,1)-1/8)<1.e-15
    print("unit sphere example: coefficient 1/8")
