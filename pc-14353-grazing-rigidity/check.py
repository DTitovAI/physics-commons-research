"""Exact local checks. Run with Python 3 and no third-party packages."""
from fractions import Fraction as F
from itertools import product

def matrix_checks():
    values = (F(1,5), F(1), F(4))
    trials = 0
    for k, h, t, v, p, z, j in product(values, values, values,
                                        (F(1,3), F(1)), values, values, (1,4,20,80)):
        u = F(1, 2**j)
        a, b = -(u+t*k)/v, -t/v
        c, d = h*a-k, h*b-1
        det = a*d - b*c
        assert det == u/v
        assert d - c*b/a == -u/(u+t*k)
        assert (h*(-t*k/v)-k)/(-t*k/v) == h+v/t
        # Pull back a stable tangent (1,-z), push forward (1,p).
        s = -(c+z*a)/(d+z*b)
        assert s < -k and s > -k-u/t
        ls, lu = a+b*s, a+b*p
        assert ls == -u/(v+t*(h+z)) and lu < -t*k/v
        assert c+d*s == -z*ls
        q = (c+d*p)/lu
        assert q > h
        js2 = ls**2*(1+z*z)/(1+s*s)
        ju2 = lu**2*(1+q*q)/(1+p*p)
        sin2 = (p-s)**2/((1+p*p)*(1+s*s))
        nextsin2 = (q+z)**2/((1+q*q)*(1+z*z))
        assert js2*ju2*nextsin2 == det**2*sin2
        assert js2/u**2 <= (1+z*z)/v**2
        trials += 1
    return trials

def disk_checks():
    # Reflection-free input data. Hit the same point P on a target disk
    # for all rays. The source and target are unit circles centered at
    # (0,0) and (1, sign*(L+1)). The singular direction has source (1,0).
    trials = 0
    for sign, L, j in product((-1,1), (2,3,10), range(3,41)):
        t = F(1,2**j)
        x, y = (1-t*t)/(1+t*t), sign*2*t/(1+t*t)
        dx, dy = 1-x, sign*L-y
        norm2 = dx*dx+dy*dy
        assert x*x+y*y == 1 and x*dx+y*dy > 0 and sign*dy > 0
        u2 = (x*dx+y*dy)**2/norm2
        assert t*t < u2 < 9*t*t
        # At this fixed target the output tangent of the angular
        # displacement is exactly |dx/dy|, of quadratic order.
        displacement = abs(dx/dy)
        assert u2/(10*L) < displacement < 4*u2/L
        trials += 1
    return trials

if __name__ == "__main__":
    print("Rational differential, slope, wedge and width checks:", matrix_checks())
    print("Rational two-circle fixed-hit checks, both orientations:", disk_checks())
    print("These finite checks do not verify the ergodic inputs or the general theorem.")
