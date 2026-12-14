"""Exact cancellations and a floating-point quadrature of two detector tests.
Python 3.9+. No stochastic sampling or external files.
"""
from math import sqrt, sin, cos, pi, exp, fsum
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Assertions required")


def parity(i):
    return (-1)**bin(i).count('1')


def packets(n,c,h):
    return [(c+i*h,c+i*h+h/4,parity(i)) for i in range(n)]


for m in range(2,11):
    n=2**(m+1)
    h=Q(1,4*n)
    p=packets(n,Q(1,2)-h/2,h)
    assert p[0][1]<Q(1,2)<p[1][0] and p[-1][1]<1
    assert sum(s for a,b,s in p)==0
    for j in range(m+1):
        # Common denominator 16*n for the endpoints. Compare integer numerators.
        assert sum(parity(i)*((8*n-1+4*i)**(j+1)-(8*n-2+4*i)**(j+1))
                   for i in range(n))==0
print("Exact interval moments through m and bin separation: m=2,...,10 OK")
assert Q(68,100)**2 < Q(8,17)
assert Q(60,100)**2 > Q(8,23)
assert Q(7,100)**2 > Q(8,7)/256
print("Exact lower bound for n'(v)/sqrt(2): 0.68 - 0.60 - 0.07 = 0.01")


def density(x):
    return 2*sqrt(2)*(sqrt(1-x)/16+sqrt(3-x)-sqrt(2-x))


def potential(x):
    # Stable difference c^(3/2) - (c-x)^(3/2).
    def term(c):
        return x*(2*c-x+sqrt(c*(c-x)))/(sqrt(c)+sqrt(c-x))
    return 4*sqrt(2)/3*(term(1)/16+term(3)-term(2))-density(0)*x


energy=min(potential(-0.125),potential(0.125))/2


def turning(x):
    lo,hi=0.,x
    for _ in range(65):
        mid=(lo+hi)/2
        if potential(mid)<energy:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2


a,b=turning(-0.125),turning(0.125)
d=b-a
assert -0.125<a<0<b<0.125
print("Potential extrema (numerical): %.10f, %.10f"%(a,b))


def local(x,v,t):
    # Follow phi''=n(0)-n(phi) for the short position box.
    def acc(w):
        return density(0)-density(w)
    dt=t/4
    for _ in range(4):
        p1,q1=v,acc(x)
        p2,q2=v+dt*q1/2,acc(x+dt*p1/2)
        p3,q3=v+dt*q2/2,acc(x+dt*p2/2)
        p4,q4=v+dt*q3,acc(x+dt*p3)
        x+=dt*(p1+2*p2+2*p3+p4)/6
        v+=dt*(q1+2*q2+2*q3+q4)/6
    return x


def orbit_cos(e,frequency,k):
    top=min(e,b)
    total=probe=0.
    for j in range(k):
        theta=pi*(j+0.5)/k
        v=a+(top-a)*sin(theta/2)**2
        speed=sqrt(2*(e-v))
        weight=sin(theta)/sqrt(energy-potential(v))/speed
        total+=weight
        probe+=weight*cos(frequency*speed)
    return probe/total


def contrast(trapped,L,K):
    # Difference of cos readings, divided by the initial L1 norm of the
    # first-bin signed phase perturbation. The same normalization is used
    # at both resolutions. The detector has Gaussian width delta.
    low,high=(d/16,d/8) if trapped else (2.25,2.25+d/16)
    l,r=sqrt(2*low),sqrt(2*high)
    n=8
    h=(r-l)/(2*n)
    rect=packets(n,l+(r-l)/4,h)
    gap=min((y[0]**2-x[1]**2)/2 for x,y in zip(rect,rect[1:]))
    half=min(d/100,gap/6)/sqrt(2*energy)
    freq=(pi/h)*(1 if trapped else 0.8)
    delta=h/5
    arr=[]
    for wall in range(2):
        x0=a+wall*d/2
        v0=wall*sqrt(2*(energy-potential(x0)))
        for i in range(L):
            x=local(x0,v0,half*(2*(i+0.5)/L-1))
            assert abs(x-x0)<min(d/64,gap/4)
            for left,right,sign in rect:
                for j in range(L):
                    u=left+(right-left)*(j+0.5)/L
                    e=x+u*u/2
                    assert (a<e<b) if trapped else (2<e<3)
                    arr.append((-1)**wall*sign*orbit_cos(e,freq,K))
    return fsum(arr)/len(arr)*exp(-0.5*(freq*delta)**2)


for trapped in [True,False]:
    vals=[contrast(trapped,l,k) for l,k in [(4,256),(8,512),(16,1024)]]
    print(("trapped" if trapped else "passing"), "normalized cos contrast:",
          " ".join("%.10g"%v for v in vals))
    assert abs(vals[-1])>1e-9
    assert abs(vals[-1]-vals[-2])<0.04*abs(vals[-1])
