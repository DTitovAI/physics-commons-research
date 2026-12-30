"""PC-91476 finite diagnostics. Python 3.9+ and NumPy. No network."""
import math
from fractions import Fraction as R
import numpy as np

pi = math.pi
v, wg = np.polynomial.legendre.leggauss(96)
u, dw = (v+1)*pi/4, wg*pi/4
def bottom(t):
    s = np.sin(t)**2
    return 2/np.sqrt((1+s)*(4+s))
def top(t):
    w = 1+3*np.sin(t)**2
    return 2/np.sqrt(w*(1+w))
def primitive(func, upper):
    p = np.asarray(upper)
    return (func(p[...,None]*(v+1)/2)@wg)*p/2

A = bottom(u) @ dw
B = 2/np.sqrt((1+np.sin(u)**2)*(4-np.sin(u)**2)) @ dw
alpha = pi*B/A
lam = 2*A/pi
assert abs(top(u)@dw-A) < 1e-13
# Independent midpoint quadrature of the coefficient.
s2 = np.sin((np.arange(1024)+0.5)*pi/2048)**2
mid = (pi/2)*np.mean(1/np.sqrt((1+s2)*(4-s2)))
assert abs(mid-B/2) < 1e-13 and abs(mid-lam*alpha/4) < 1e-13
print(f"A={A:.10f} B={B:.10f} alpha={alpha:.10f} lambda={lam:.10f} c={mid:.10f}")

# Recover cosine modes by a cut jump, with 0 as the subtracting point.
w = 1+3*np.sin(u)**2
wt = dw*6*np.sin(u)*np.cos(u)
phase = pi/A*primitive(top,u)
for x in [0.02,0.15,0.5,0.8,1.0]:
    theta = pi/A*primitive(bottom,np.arcsin(np.sqrt(x)))
    for j in range(1,5):
        jump = np.sin(j*phase)*np.sinh(j*alpha)/pi
        val = (jump*(1/(x+w)-1/w)) @ wt
        assert abs(val-(math.cos(j*theta)-1)) < 2e-8
print("cut representation: 20 comparisons OK")

# Invert the bottom coordinate by bisection. Compare the first several
# storage cosine coefficients against an exponential envelope.
theta = pi*(np.arange(256)+0.5)/256
lo, hi = np.zeros_like(theta), np.full_like(theta,pi/2)
for _ in range(56):
    t = (lo+hi)/2
    left = primitive(bottom,t) < theta*A/pi
    lo, hi = np.where(left,t,lo), np.where(left,hi,t)
x = np.sin((lo+hi)/2)**2
assert abs(np.sqrt(x[0])/np.sin(theta[0]/2)-lam)<1e-4
for weight in [1.,1.5,2.5,3.3,4.]:
    coeff = [abs(2*np.mean(np.cos(j*theta)*weight/(weight+x))) for j in range(1,9)]
    # The proof uses every INTERIOR strip, never the boundary.
    assert all(y < 11*np.exp(-(alpha-0.4)*j) for j,y in enumerate(coeff,1))
    if weight == 1.:
        ratios = [y*np.exp(alpha*j) for j,y in enumerate(coeff,1)]
        assert ratios[1]>11 and all(8.4*j<r<8.6*j for j,r in enumerate(ratios,1))
        print("endpoint stress test: boundary envelope with prefactor 11 fails")
print("storage coefficients: 40 finite comparisons OK")

# Exact rational loss decomposition for three allowed grids and both orders.
for n in [3,6,10]:
    for origin,spacing in [(R(1),R(1,2*n)),(R(3,2),R(1,2*n)),(R(1),R(1,n-1))]:
        for reverse in [False,True]:
            grid = sorted([origin+i*spacing for i in range(n)],reverse=reverse)
            def poly(t):
                return sum((-1)**j*(j+2)*t**j for j in range(n))
            def coeff(o):
                den = math.prod(1-o*o/(u*u) for u in grid if u!=o)
                assert abs(den)>=R(1,4*n)**(n-1)
                return o*poly(-o*o)/den
            cf = list(map(coeff,grid))
            for rate in [R(0),R(1,20),R(2,5),R(1)]:
                s = rate*rate
                lhs = sum(c*o*rate/(s+o*o) for c,o in zip(cf,grid))
                rhs = rate*poly(s)/math.prod(1+s/(o*o) for o in grid)
                assert lhs==rhs
print("loss partial fractions: 72 exact comparisons OK")

# Read the normalized odd monomial's squared distance from the Gram
# equations by exact elimination and from the explicit product separately.
for n in (2,3,4):
    M = n*n
    exps = list(range(0,2*M+1,2))+list(range(1,2*n,2))
    for a in range(1,2*n,2):
        order = [b for b in exps if b!=a]+[a]
        matrix = [[R(1,i+j+1) for j in order] for i in order]
        while len(matrix)>1:
            row = matrix[0]
            matrix = [[z-x[0]*y/row[0] for y,z in zip(row[1:],x[1:])] for x in matrix[1:]]
        target = R(1,2*a+1)*math.prod(R(a-b,a+b+1)**2 for b in order[:-1])
        assert matrix[0][0]==target
print("Gram distances: 9 exact squared norms OK")
