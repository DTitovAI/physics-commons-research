"""Finite controls only. The analytic constructions use infinitely many masses."""
from fractions import Fraction as Q
from math import factorial, sinh, cosh, exp, fsum, sqrt
import json
assert Q(factorial(7))*Q(16,105)==768
assert Q(18,384)*Q(768,4)==9

# Numerical G, B, P of a single scalar polarization at a=1.
# Remove the common 2 pi. Use E=m cosh(y).
def shell(m):
    n = 8000
    h = 14/n
    a = [[],[],[]]
    for i in range(1,n+1):
        v = h*i
        k2 = (m*sinh(v))**2
        wt = (1 if i==n else (4 if i%2 else 2))*h/3
        y = wt*k2*exp(-m*cosh(v))
        for row,z in zip(a,[9*m**4,3*m*m*k2,k2*k2]):
            row.append(y*z)
    return list(map(fsum,a))

def solve(rows, b):
    a = [list(row)+[v] for row,v in zip(rows,b)]
    for j in range(len(a)):
        r = max(range(j,len(a)),key=lambda i:abs(a[i][j]))
        a[r],a[j] = a[j],a[r]
        assert abs(a[j][j])>1.e-9
        a[j] = [u/a[j][j] for u in a[j]]
        for i in range(len(a)):
            if i!=j:
                a[i] = [u-a[i][j]*v for u,v in zip(a[i],a[j])]
    return [r[-1] for r in a]

rows = list(zip(*[shell(m) for m in (1.,2.,3.)]))
base = list(map(fsum,rows))
light = [shell(2.**(-i)) for i in range(1,9)]
b = [fsum(u*2**(-i) for i,u in enumerate(row,1)) for row in zip(*light)]
change = solve(rows,b)
lam = min(1.,0.4/max(map(abs,change)))
weights = [1-lam*d for d in change]
assert min(weights) >= 0.59
for r,x,y in zip(rows,base,b):
    assert abs(fsum(u*v for u,v in zip(r,weights))+lam*y-x)<x*1.e-12

# Integer copies in derivative span. A dependent analytic example v=(m,m^2,m+m^2).
# This tests the multiplicity argument only. It is not the free field kernel.
k = 100
for i in range(101):
    m = Q(i,100)
    total = 5 + (1-m)/k
    sq = 13 + (1-m*m)/k
    disc = 2*sq-total**2
    assert 0<disc<(total-2)**2
    x,y = (float(total)-sqrt(disc))/2,(float(total)+sqrt(disc))/2
    for f in (lambda t:t, lambda t:t*t, lambda t:t+t*t):
        assert abs(f(1)+k*(f(2)+f(3))-f(float(m))-k*(f(x)+f(y))) < 2.e-12
print(json.dumps(dict(uv_numerator=9, matched_components=3,
    fitted_weights=[round(v,6) for v in weights], extra_shells=8,
    relative_residual_below=1.e-12, dependent_toy_cases=101),sort_keys=True))
