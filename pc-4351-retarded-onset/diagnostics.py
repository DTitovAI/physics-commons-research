"""Floating-point stress tests. Only checks.py certifies constants."""
from math import pi, cos, tanh, cosh, log, exp, log1p, fsum, sqrt, acosh
assert __debug__

def kernel_mass(t):
    z=exp(-pi*t)
    return 2/pi*(log1p(z)-log1p(-z))

def transform(w):
    n=80000
    dt=4/n
    # Integrate 2 k(t) cos(wt) from 0 to 16 with t=x^2.
    return dt*fsum(4*x*kernel_mass(x*x)*cos(w*x*x)
                   for x in ((j+.5)*dt for j in range(n)))

for w in [0,.125,1,4,20,80]:
    m = 2*tanh(w/2)/w if w else 1
    assert abs(transform(w)-m) < 1e-7
print("Direct kernel transforms at 6 frequencies match within 1e-7.")

def potential(z,r):
    # Arcsine average of log absolute value about a shifted center.
    if abs(z)<=r:
        return log(r/2)
    return log((abs(z)+sqrt(z*z-r*r))/2)

for d,n,a,c,loss in [(1,100,1.6,8,.04),(2,16,1.4,4.2,.02),
                     (3,8,1.3,3.5,.05),(4,5,1.25,3,.04)]:
    h=pi/n
    A,B,C=[cosh(z*h) for z in (1,a,c)]
    center,r=(A+B)/2,(B-A)/2
    ceiling=max(1,log(4*(A+B)/(B-A))/log1p(2*A/(C-A)))
    # Concentrate points at the endpoints and both sides of the pole.
    ys=[1,A,B,center]+[1+exp(j/200) for j in range(-4800,2401)]
    ys.extend(t+e*10**(-k) for t in (A,B,C)
              for e in (-1,1) for k in range(1,15))
    for y in ys:
        if y==C or y<1:
            continue
        ratio=(potential(center+y,r)-potential(center-y,r))/log1p(2*min(C,y)/abs(C-y))
        assert 0 <= ratio <= ceiling+1e-9
    # Check the Jensen step independently by quadrature.
    m=4000
    observed=fsum((c*h/acosh(center+r*cos(pi*(j+.5)/m)))**(d/2)
                  for j in range(m))/m
    lower=(c*h/sqrt(A+B-2))**(d/2)
    assert observed >= lower and (1-loss)*(1+19/21*(observed-1))>ceiling
    print("d",d, "kernel ratio stress test and time average passed.")
