"""Auxiliary tests for PC-5553. Standard library only. Run without -O."""
from fractions import Fraction as F
from itertools import product
from math import pi, sin, cos, sqrt, acos

assert __debug__
one = F(1)
bits = (0, 1)

# Probability and mass bounds. All comparisons here are rational.
eta = F(1, 512)
fail = (1 - (1-eta)/16)**100
direct = (eta-fail)/(1-fail)
assert 0 < direct < 1 and direct + (1-direct)*fail == eta
assert F(7,16)-F(4,16) == 96*eta
assert (F(15,16)-F(3,16))**2 > F(31,64)
limit = F(1,1024)
assert F(1,2) + F(5,64) + F(22,7)/8 < 1-limit**2
assert F(1,4) + 4*limit**2 + F(1,32)**3 + 4*limit < (1-limit**2)/3
assert F(1,4) + limit/2 < F(1,3)
print("Exact fallback identity, floor constants, mass and marginal slack passed.")

def pr(x, y, mask):
    return mask, mask ^ (x & y)

def step(x, y, a, b, m, n):
    # a ^ b is the comparison for the lower bits.
    l, r = a ^ x, b
    i, j = pr(x, r, m)
    k, h = pr(y, l, n)
    return a ^ (x & l) ^ i ^ h, b ^ (y & r) ^ j ^ k

for x,y,a,b,m,n in product(bits, repeat=6):
    aa, bb = step(x,y,a,b,m,n)
    assert aa ^ bb == (x if x != y else a ^ b)

for j, h in product(range(128), repeat=2):
    a, b = 1, 0
    for i in range(7):
        a, b = step(j>>i & 1, h>>i & 1, a, b, i & 1, (i+1) & 1)
    assert a ^ b == int(j >= h)
for table in product(bits, repeat=5):
    for index in range(5):
        for masks in product(bits, repeat=4):
            a, b = 0, table[0]
            for i, mask in enumerate(masks, 1):
                x, y = pr(index == i, table[0] ^ table[i], mask)
                a, b = a ^ x, b ^ y
            assert a ^ b == table[index]
print("Exhaustive comparator update, 7-bit comparisons, five-slot readout passed.")

def unit(t):
    return 2*t/(1+t*t), (1-t*t)/(1+t*t)

# Every support test uses a rational sine/cosine parameter for each angle.
count = 0
for lam in [F(1,2**k) for k in (1,2,3,4,6,10,16,46,100)] + [F(99,100)]:
    s,c = unit(lam)
    levels = [one]
    while levels[-1] > s:
        levels.append(levels[-1]/2)
    rays = set([F(i,24) for i in range(25)] +
               [min(one, lam*F(i,16)) for i in range(1,129)])
    for u in sorted(rays):
        a,w = unit(u)
        H = one if not a else min(t for t in levels if t >= min(one, 2*s/a))
        assert (c-w)**2 + (s*a)**2 == (1-c*w)**2
        assert H*a <= 4*s
        if H < 1:
            assert w < c and s*a <= H*(1-c*w)
        A, D, E = 2*(1+c)*H*a/s, 2*H*H*(w-c)/(1-c), 2*H*H*(w+c)/(1-c)
        assert 0 <= A <= 16 and D <= 2 and E >= 0
        assert D <= 0 or A <= 4
        if 2*a >= s:
            assert A >= 1 and -D <= 4*A
        else:
            assert H == 1 and A <= 2 and D >= 1
        count += 1
print("Rational cap and coefficient checks passed on",count,"state-setting pairs.")

for m in (1,2,3,4,8,16,41,59,95):
    lam = F(1,2**(m+5))
    u = [8*lam*2**i for i in range(m)]
    v = [lam/t for t in u]
    assert max(u) == max(v) == F(1,8)
    geo = coord = bad = F(0)
    for i in range(m):
        for j in range(i+1,m):
            ratio = u[i]*v[j]/lam
            assert ratio == F(1,2**(j-i))
            g = (1-ratio)**2/((1+u[i]**2)*(1+v[j]**2))
            bad += 1-g
            geo += 2*ratio
            coord += u[i]**2 + v[j]**2
    assert geo == 2*m-4+F(4,2**m)
    assert coord <= F(1,72) and bad <= geo+coord <= 2*m
    if m == 41:
        assert lam == F(1,2**46) and F(m*m,8) > 5*m
print("Triangle bound passed through m=95. At lambda=2^-46 it excludes k=2 under nesting.")

def masses(u,v):
    A, B = u*u/(1+u*u), v*v/(1+v*v)
    assert A+B <= 1
    # shared uniform intervals [0,A), [A,1-B), [1-B,1)
    return [(A,1,0),(1-A-B,0,0),(B,0,1)]

def residual(u,v):
    R = [F(0)]*4
    for mass, a, b in masses(u,v):
        for mask in bits:
            i,j = pr(int(u>0) & (1-a), int(v>0) & (1-b), mask)
            R[2*(i^a)+(j^b)] += mass/2
    assert sum(R) == 1 and R[0] == R[3] and R[1] == R[2]
    if not u:
        assert 2*R[3] == 1/(1+v*v)
    elif not v:
        assert 2*R[3] == 1/(1+u*u)
    else:
        assert R[3] == 0
    return R

def product_terms(lam,r,u,v,t):
    if not u or not v:
        return F(0)
    A,B = u*u/(1+u*u), v*v/(1+v*v)
    den = (1+u*u)*(1+v*v)
    # Integrated high thresholds and low factors. No floating quadrature here.
    high = (A*B + lam**2*(1-A)*(1-B) - 2*lam*u*v/den) if u*v>lam else F(0)
    if u <= r and v <= r:
        X,Y = u/r,v/r
        low = lam**2*((1-X)**2+2*X*(1-X)*(1-Y)+X**2*(1-Y)**2)
    elif u > r and v > r:
        low = F(0)
    else:
        x,y = min(u,v),max(u,v)
        end = min(one,lam/x)
        low = 2*x*lam*(end-y)-x*x*(end*end-y*y) if end>y else F(0)
    assert low == max(0,lam-u*v)**2
    # Angular integral evaluated analytically.
    return (high + (low+2*lam*u*v*(1-t))/den)/(1-lam**2)

def direct_law(lam,u,v,t):
    # Orthogonal rows (+,-) are (1,u exp(i phi)),(-u exp(-i phi),1)
    # and (1,-v exp(i psi)),(v exp(-i psi),1). t=cos(phi+psi).
    den = (1+lam**2)*(1+u*u)*(1+v*v)
    cross = 2*lam*u*v*t
    return [(1+(lam*u*v)**2-cross)/den,
            (v*v+(lam*u)**2+cross)/den,
            (u*u+(lam*v)**2+cross)/den,
            ((u*v)**2+lam**2-cross)/den]

n = 0
for r in [F(1,32),F(1,64),F(1,100),F(1,1024),F(1,2**23)]:
    lam = r*r
    p = lam**2/(1+lam**2)
    # The unswitched AND would incorrectly give p at (0,1).
    assert direct_law(lam,F(0),one,one)[3] == p/2
    assert 2*p/(1+r*r)>p and direct_law(lam,r,r,one)[3] == 0
    radii = set([F(0),8*lam,9*lam,r/2,r,2*r,F(1,8),F(1,3),F(1,2),one])
    if r == F(1,2**23):
        radii.update(8*lam*2**i for i in range(41))
    for u,v in product(sorted(radii),repeat=2):
        R = residual(u,v)
        A,B = u*u/(1+u*u),v*v/(1+v*v)
        for t in (one,-one,F(0),F(3,5),F(-5,13)):
            J = product_terms(lam,r,u,v,t)
            L = [1-A-B+J, B-J, A-J, J]
            assert min(L)>=0 and sum(L)==1
            P = [(1-2*p)*a+2*p*b for a,b in zip(L,R)]
            assert P == direct_law(lam,u,v,t)
            n += 1
print("All four Born probabilities matched exactly on",n,"tests including poles and grid.")

# Independent midpoint smoke tests of angular and mixed-density integrals.
N = 32768
for phi,psi in [(0,0),(pi,0),(1.2,-1.0),(3.0,1.1),(0.8,0.7)]:
    val = 0.0
    for i in range(N):
        t = 2*pi*(i+0.5)/N
        val += max(0,cos(phi-t)) * (cos(psi+t)<0)
    assert abs(val/N-(1-cos(phi+psi))/(2*pi)) < 4/N
for lam,u,v in [(1/1024,1,1),(1/1024,1/40,1/20),(1/4096,1/24,1/240)]:
    A, B = u*u/(1+u*u), v*v/(1+v*v)
    val = 0.0
    # Integrate dF/da at b=B along a.
    for i in range(N):
        a = A*(i+0.5)/N
        x = sqrt(a/(1-a))
        if x*v>lam:
            val += B-lam*lam*(1-B)-lam*(1-2*a)*sqrt(B*(1-B)/(a*(1-a)))
    assert abs(val/N-max(0,u*v-lam)**2/((1+u*u)*(1+v*v)*A)) < 5/N
print("Floating midpoint smoke tests passed. These tests do not replace the continuum proof.")

# Independent integration of the normalized density over t after azimuth averaging.
def circle_mean(C, D):
    if D >= C:
        return D
    if D <= -C:
        return 0.0
    theta = acos(-D/C)
    return (C*sin(theta)+D*theta)/pi

states = [(0.93,0.61), (0.125,0.0), (0.125,0.125), (0.125,1.0),
          (2.0**-10,0.04), (2.0**-20,0.8), (2.0**-46,0.125), (2.0**-46,2.0**-46)]
for lam,u in states:
    s,c = unit(lam)
    a,w = unit(u)
    H = 1.0
    while a and H/2 >= 2*s/a:
        H /= 2
    # Avoid subtracting cosines close to one.
    delta = 2*lam*lam/(1+lam*lam)
    D = 2*H*H*(1-(2*u*u/(1+u*u))/delta)
    E = 2*H*H*(w+c)/delta
    A = 2*(1+c)*H*a/s
    tot = 0.0
    for i in range(N):
        t = (i+0.5)/N
        C = A*sqrt(1-H*H*t*t)
        tot += circle_mean(C,D*t)+circle_mean(C,-E*t)
    assert abs(tot/N-1)<5/N
print("Density normalization smoke tests passed, including lambda=2^-46.")
lam = F(1,1024)
s,c = unit(lam)
K = 1
while 2**(K-1)*s < 1:
    K += 1
b = (K-1).bit_length()
assert (K,b,107*K-1,214*b+106) == (11,4,1176,962)
print("At lambda=1/1024, parallel <=1176, adaptive <=962, 128/lambda^4 =",int(128/lam**4))
