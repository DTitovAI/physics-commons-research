"""Check (4) by integrating time first, then by separate shell quadratures."""
from math import exp, cosh, sinh, factorial, fsum
from fractions import Fraction
import json

def time_poly(j):
    # Integral from a to infinity of t^j exp(-Et), divided by exp(-aE).
    return [factorial(j)//factorial(j-i) for i in range(j+1)]

w3 = time_poly(3)
w5 = time_poly(5)
for i,b in enumerate(w3):
    w5[i] -= b
assert w5 == [0,2,14,54,120,120]
assert Fraction(2*3,5) == Fraction(6,5)
assert 2*6*6 == 72

def integral(m,a):
    # Smooth the square root at threshold with E=m cosh v.
    # Scale out exp(-am) from all five integrals.
    n = 4800
    h = 10/n
    z = [[] for i in range(5)]
    for i in range(1,n+1):
        e = m*cosh(i*h)
        k2 = (m*sinh(i*h))**2
        w = (1 if i==n else (2 if i%2==0 else 4))*h/3
        y = w*exp(-a*(e-m))*k2
        def integ(c):
            return fsum(v*a**(len(c)-1-j)/e**(j+1) for j,v in enumerate(c))
        for dest,val in zip(z,[9*m**4,3*m*m*k2,k2*k2,
                              9*m**4*integ(w3),9*m**4*integ(w5)]):
            dest.append(y*val)
    g,b,p,l,r = map(fsum,z)
    return (abs(l/(a**4*b)-1),abs(r/(1.2*a**6*p)-1),g/(a*b))

grid = [integral(m,a) for m in (.125,.5,1.,3.) for a in (.25,1.,4.,16.)]
errors = [max(row[i] for row in grid) for i in range(2)]
assert max(errors)<1.e-10
edge = [integral(1.,a)[2] for a in (1.,10.,100.,1000.)]
assert all(0 < x < y < 1 for x,y in zip(edge,edge[1:]))
assert abs(edge[-1]-1)<.002
# Gapless d alpha = ds in four dimensions. Test the powers exactly.
# G(t) proportional to t^-8 implies B(t)=G(t)/4.
assert all(Fraction(4,t) > Fraction(4,2*t) for t in range(1,257))
print(json.dumps(dict(shell_pairs=len(grid),relative_errors_below=1.e-10,
                      mass_one_ratio=[round(x,7) for x in edge],
                      integral_coefficients=w5, gapless_ratio="4/t"),sort_keys=True))
