"""Exact arithmetic and finite diagnostic identities. No finite test replaces the proof."""
import itertools
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Assertions must be enabled")


def q(x):
    return Q(str(x))


l, h = q(.999), q(1.011)
b0, b1 = q(1.009), q(1.010)
delta, eta = q(.0001), Q(1, 10**6)
c0, c1 = q(1.420), q(1.423)
eps = Q(1, 10**32)
assert (l+q(4.2))**2 < 28 and (l+2)**2/l**6 < 20
assert (l+4)**2 < 25 and 28+(20+25*Q(16, 15))*eps < 40
assert q(.9998) < 1-delta and b0-1 > 2*delta
assert (c0+delta)**2 < 1+b0*b0 <= 1+b1*b1 < (c1-delta)**2
assert (2+2*b1+2*eta)*eta < 5*eta < delta/2
assert min(2, 2*b0)-delta > q(1.99)
assert 2+delta < q(2.004) < q(2.014) < 2*b0-delta
assert 2*b1+delta < q(2.1) and q(2.1)**2 < 5*l*l
# max-norm shell k has 8k sites, sum k^-5 <= 1+1/4
assert 4*(1+Q(1, 4))/l**8 < 100 and 200*eps < eta**2
assert 2-8*5*eta > 1+100*eps
print('01 PASS  core, reference shells and lattice derivative margins')


def cs(r, x):
    return 1-x*x/(2*r*r)


assert 2*l*l > h*h
assert q(.48) < cs(l, h) <= cs(h, l) < q(.52)
assert -q(.03) < cs(l, c1) <= cs(h, c0) < q(.03)
assert cs(h, q(1.98)) < -q(.91)
assert q(2.24)**2 > 5 and q(.52)**2 < (5-q(2.24))/8  # cos^2(54 degrees)
assert q(.91)**2 > Q(3, 4)
assert q(.031)-q(.031)**3/6 > q(.03)
assert -q(.91) < 2*q(.48)**2-1 <= 2*q(.52)**2-1 < -q(.03)
assert q(.85)**2 < 1-q(.52)**2 and 1-q(.48)**2 < q(.88)**2
assert q(.99)**2 < 1-q(.03)**2
assert -q(.91) < -q(.52)*q(.03)-q(.88)
assert q(.52)*q(.03)-q(.85)*q(.99) < -q(.03)
survivors = []
for deg in range(4, 7):
    for v in itertools.product("SRL", repeat=deg):
        if sum({'S': 54, 'R': 80, 'L': 150}[x] for x in v) >= 360:
            continue
        if any(x == 'S' and (v[i-1] != 'L' or v[(i+1) % deg] != 'L')
               for i, x in enumerate(v)):
            continue
        survivors.append(''.join(v))
assert survivors == ['RRRR']
assert (1+b0-2*delta)**2*(1-q(.03)**2) > q(2.006)**2
assert 1+b1+2*delta < q(2.012)
assert 2*(1+delta)**2 < c0**2 < c1**2 < 2*(b0-delta)**2
words = [''.join(v) for v in itertools.product("AB", repeat=4)
         if len(set(v)) == 2 and v[:2] == v[2:]]
assert words == ['ABAB', 'BABA']
assert (h*h-l*l)/(2*c0) < q(.009)
assert l*l-(c1/2+q(.009))**2 > q(.68)**2
assert h*h-(c0/2-q(.009))**2 < q(.75)**2
assert q(.018)**2+q(.07)**2 < l*l
print('02 PASS  all 1053 angular words at degrees 4-6, opposite types, chord multiplicity')

assert 2*l*l*q(.99) > 1 and 2*h < 3
# 2 |rr'-ad| |psi| <= h*(u^2+v^2+2 psi^2)
assert 1+h < 6 and 2*h+2*h*h*q(.031)/6 < 6
assert 1+2*3*9 <= 60 and Q(1, 120)-12*5*eta > Q(1, 200)
assert Q(1999, 1000)-Q(3, 2) > q(.4)
assert 16-6*(q(1.001)+q(.4)) > 0
# Failure guard: leaving out the penalty destroys this last estimate.
assert 0-6*(q(1.001)+q(.4)) < 0
assert (1+40/l)**2 < 2000 and (1+4/l)**2 < 30
assert 4**2*9 <= 12**2 and 30*h+1 < 40
assert 160*eta < l and 2*40**2 < 60**2 and 60**2*32 < 400**2
assert (h+60*eta)**2/2 < l*l and l-60*eta > q(.9)
assert (2+400*eta)/l < 4 and 60*eta/l < 1
assert h*30**2/2 < 1000 and 1-((Q(11, 7)+q(.031))/2)**2/2 > h/2
print('03 PASS  strain, defect budget, chart drift and coverage constants')

# Derivative estimates for dyadic cutoffs using |chi'|, |chi''| <= 100.
# |chi'| = 30 t^2(1-t)^2, |chi''| = 60 |1-2t| t(1-t).
assert 30 < 100 and 60 < 100
assert 2**8+2*300*2**7+500*2**6 < 10**6
assert 2*(2**7+300*2**6) < 10**6
assert 81*10**6*400**2 < 2*10**13
assert 2*81*8*10**6*1000 < 10**13
assert 2*81*8*10**6 < 2*10**9
assert 30*10**6 < 10**8
assert 3*10**9*2*10**15+2*10**13*2000 < 10**26
assert 2*10**26 < 10**27 and 10**27*eps < Q(1, 1000)
assert Q(1, 200)-10**27*eps > q(.004) and q(.4)-10**27*eps > q(.39)
print('04 PASS  dyadic projection, reindexing, summation and absorption')

# Compare the first variation in a distorted patch with telescoping rows and
# columns. Cross terms, reflections, offsets with one zero coordinate included.
a, d = 1-eta/3, b0+eta/5


def f(m, n):
    return (m**3+2*m*n*n+3*n*n-5*n, n**3-3*m*m*n+7*m*n+2*m)


def G(m, n, j):
    return (a*m, d*n)[j]/((a*m)**2+(d*n)**2)**4


for radius in (1, 2, 5, 9):
    Z = range(-radius, radius+1)
    for j in [0, 1]:
        direct = proj = deriv = weight = Q(0)
        for m, n in itertools.product(Z, Z):
            if not (m or n):
                continue
            g = G(m, n, j)
            direct += g*f(m, n)[j]/2
            v = (m, n)[j]
            deriv += g*v/2
            if v > 0:
                for k in range(-v, v):
                    if j == 0:
                        delta_f = f(k+1, n)[j]-f(k, n)[j]
                    else:
                        delta_f = f(m, k+1)[j]-f(m, k)[j]
                    proj += g*delta_f/2
                    weight += g/2
        assert direct == proj and deriv == weight and deriv > 0
        assert direct != 2*proj  # wrong half factor
print('05 PASS  direct first variation = reflected sums at radii 1,2,5,9')

# Local star: compute the derivative directly from the edge and chord formulas.
# Angle variations sum to zero. Omitting the angular constraint would leave a term.
u = [Q(i, 1000) for i in (2, -1, 5, 4)]
v = [Q(i, 100) for i in (1, 2, -4, 1)]
g = a*a+d*d-1-b0*b0
r = [a, d, a, d]
s = [1, b0, 1, b0]
edge = sum((r[i]-s[i])*u[i] for i in range(4))
chord = g*sum(2*r[i]*u[i]+2*r[i-1]*u[i-1]+2*a*d*v[i] for i in range(4))
target = (2*(a-1)+8*g*a)*(u[0]+u[2])/2 + (2*(d-b0)+8*g*d)*(u[1]+u[3])/2
assert sum(v) == 0 and edge+chord == target and edge+2*chord != target
assert target+2*a*d*g*v[0] != target
# A residual common dilation equation alone would miss an anisotropic variation.
assert (1*a+(-a/d)*d) == 0 and u[0]+u[2] != a/d*(u[1]+u[3])
print('06 PASS  independent axial derivatives, angle cancellation, missing-factor guards')

# Derivatives of r^-6 H(r^-2), tested on monomials H=x^k.
for k in range(31):
    assert (6+2*k)*(7+2*k) == 42+30*k+4*k*(k-1)
print('07 PASS  analytic approximation weights, monomials 0-30')
