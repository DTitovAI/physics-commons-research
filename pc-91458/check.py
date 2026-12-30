"""Independent numerical consistency tests for the identities in the proof.
Synthetic divisors test the expansions, not the existence of extremizers.
Python 3, standard library only.
"""
from cmath import exp
from math import cos, sin, pi, tan, atan2
from random import Random

rng = Random(91458)
def test(a, b, tol=4e-9):
    assert abs(a-b) <= tol*(1+abs(b)), (a,b)

def symmetric(n):
    vals = [(j + rng.uniform(.24,.76))*pi/(n//2) for j in range(n//2)]
    return sorted(vals + [2*pi-x for x in vals] + ([pi] if n%2 else []))

def mom(xs,k):
    return sum(cos(k*x) for x in xs)

def pd(w, q):  # w P'(w)/P(w) directly from the product
    s = w/(w-1)
    d = q*q
    while d > 1e-19:
        s += d*w/(d*w-1) + d/(w-d)
        d *= q*q
    return s

def divisors(q,m):
    xs = symmetric(m)
    atoms = [0.] + xs
    ys = symmetric(2*m)
    l = m+1
    force = [sum(1/tan((x-y)/2) for y in atoms if x != y) for x in atoms]
    for k in range(1,19):
        lhs = sum(sin(k*x)*f for x,f in zip(atoms,force))
        rhs = (l-k)*mom(atoms,k) + sum(mom(atoms,j)*mom(atoms,k-j) for j in range(1,k))
        test(lhs,rhs)
    for t in [.133,.71,1.31,2.03]:
        w = exp(1j*t)
        z = w*q**.5
        # Direct z d/dz log L and t derivative of log |D_*|.
        actual = -2*m + 2*sum(pd(z*exp(-1j*x)/q,q) for x in xs)
        actual -= sum(pd(z*exp(-1j*y),q) for y in ys)
        actualD = (1j*(-l + sum(pd(w*exp(-1j*y)/q,q) for y in ys)
                      + 2*pd(-w/q,q)-2*sum(pd(w*exp(-1j*x),q) for x in atoms))).real
        approx = 0j
        approxD = -sum(1/tan((t-x)/2) for x in atoms)
        for k in range(1,251):
            d=q**k
            X=mom(xs,k)
            H=mom(ys,k)/2
            approx += 2*((H-d*X)*z**k-(d*d*H-d*X)*z**(-k))/(1-d*d)
            B=4*(d*(H+(-1)**k)-d*d*(1+X))/(1-d*d)
            approxD += B*sin(k*t)
        test(actual,approx)
        test(actualD,approxD)

def phases(m):
    # A real Blaschke product with two noncentral zeros.
    roots = [.23,-.32]
    def beta(t):
        return m*t+sum(2*atan2(x*sin(t),1-x*cos(t)) for x in roots)
    ys=[]
    for j in range(2*m):
        lo,hi=0.,2*pi
        for step in range(60):
            mid=(lo+hi)/2
            if beta(mid)<pi*(j+.5):
                lo=mid
            else:
                hi=mid
        ys.append((lo+hi)/2)
    for k in range(1,2*m-4):
        test(mom(ys,k)/2,sum(x**k for x in roots))
    for z in [.69, .23+.54j, -.83j]:
        Q=(1-.23*z)*(1+.32*z)
        N=z**(m-2)*(z-.23)*(z+.32)
        product=1
        for t in ys:
            product *= 1-z*exp(-1j*t)
        test(product,Q*Q+N*N)
        deriv=(m-2)/z+sum(1/(z-x)+x/(1-x*z) for x in roots)
        test(4/pi*N*Q/(Q*Q+N*N)*deriv,
             sum(2j/pi*(-1)**j/(exp(1j*y)-z) for j,y in enumerate(ys)))

for m in range(1,13):
    for q in (.15,.43,.74):
        divisors(q,m)
for m in (4,5,9,13,24,31):
    phases(m)
print("PASS: 36 synthetic divisor sets, 144 annulus and dual comparisons, 648 cotangent identities.")
print("PASS: 6 finite Blaschke products, switch moments, polynomial factors and phase derivative.")
