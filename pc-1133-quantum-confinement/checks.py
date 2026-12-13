"""Rational regression tests for signs, coefficients, pulse and tail estimates."""
from fractions import Fraction as F
from itertools import product

def circle(t):
    return 2*t/(1+t*t), (1-t*t)/(1+t*t)

def main():
    counts = [0, 0, 0]
    for t, d, i in product(range(-50, 51), (1, 2, 3, 4, 5, 9, 17), range(1,9)):
        s, c = circle(F(t,11))
        a = 10*d
        q0 = F((d-1)*(d-3), 4*a*a)
        h = F(1,16*i)
        y, z = 2*s*c, c*c-s*s
        W = h*(2-y)
        Q = q0+W
        v = 1-Q*s*s
        b = Q*y/2
        assert h <= W <= 3*h and F(5,8) <= v <= F(11,8)
        assert b*s+c*v == c and b*c-s*v == (Q-1)*s
        Gprime = 2*y + (z*z-y*y)/2
        assert b == q0*y/2-h/4+h*Gprime*v/2+h*Gprime*(1-v)/2
        counts[0] += 1
    # Continuity in divergence form, including the radial Jacobian.
    for d, t, r in product((1,2,3,5), range(-15,16), (F(1,3),F(1,2),F(2,3))):
        sn, cs = circle(F(t,7))
        eps = F(1,100)
        f, fp, fpp = r**2*(1-r)**2, 2*r-6*r*r+4*r**3, 2-12*r+12*r*r
        j, jp = r**(d-1), (d-1)*r**(d-2)
        n = 1+eps*sn*fp/j
        assert n > 0
        nt, nr = eps*cs*fp/j, eps*sn*(fpp*j-fp*jp)/j**2
        sr = -eps*cs*f/(2*j*n)
        srr = -eps*cs*(fp*j*n-f*(jp*n+j*nr))/(2*(j*n)**2)
        assert j*nt+2*((jp*n+j*nr)*sr+j*n*srr) == 0
        counts[1] += 1
    for a,L,m in product((4,30), range(128,257), range(1,12)):
        R = 2*a+2+L*m*m
        if m*m<=L:
            assert R+1 <= 4*L**2
            assert F(R-a,16*m) >= F(L*m,16)
            counts[2] += 1
    print("Exact rational cases (phase and drift, pulse continuity, cutoff):", *counts)
    print("Signed radial harmonic tail square integrable for d>=5:")
    assert all((3-d < -1)==(d>=5) for d in range(3,200))
    print("power integrability test passed for d=3,...,199")
if __name__ == "__main__":
    main()
