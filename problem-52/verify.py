"""Exact arithmetic for the variational estimates in proof.md. Standard Python 3."""
from fractions import Fraction as F
from math import factorial


def moment(degree, rate):
    """Integral from zero to infinity of r^degree exp(-rate*r)."""
    return F(factorial(degree), rate ** (degree + 1))


def direct(a, b):
    # Integrate the Newton potential of the b orbital against the a density.
    return 4*a**3*(moment(1, 2*a) - moment(1, 2*(a+b)) - b*moment(2, 2*(a+b)))


def hydrogen_trial(a, b):
    xy = a*b
    # Integrate the norm and kinetic and Coulomb matrix elements in the singlet.
    overlap2 = 16*xy**3*moment(2, a+b)**2
    one_electron = (a*a+b*b)/2 - (a+b)
    # <a|(1/r)|b> / <a|b> is a ratio of radial integrals.
    cross = overlap2*(xy-2*moment(1, a+b)/moment(2, a+b))
    c = (a+b)/2
    return (one_electron + cross + direct(a, b) + overlap2*direct(c, c))/(1+overlap2)


def charge_bound(z):
    # Represent r+s*sqrt(2) by its two rational coefficients.
    k = F(3*z-2, 4)
    radial = (F(1, 4) + 2*k*k, k)
    return (-z*z/2 - radial[0] + 2*(z-F(5,16))**2, -radial[1])


def shell(k, z):
    direct_sum = 2*sum(min(s, j)**2 for s in range(1,k+1) for j in range(1,k+1))
    d = F(k*(k+1)*(k*k+k+1), 3)
    assert d == direct_sum
    gap = (F(1,k*k)-F(1,(k+1)**2))/2
    a = z-d/(2*k)
    assert a > 0
    center = k*a*a-2*k*z*a+d*a
    neighbors = -2*k*z*z+gap*z*z
    bound = gap*z*z-2*d*z+d*d/(2*k)
    assert neighbors-2*center == bound
    return bound


def main():
    a, b = F(1), F(1,4)
    energy = hydrogen_trial(a,b)
    assert direct(a,b) == direct(b,a) and direct(a,a) == F(5,8)
    assert energy == F(-323247,631072) and -F(1,2)-energy == F(7711,631072)
    # Both expressions are quadratic over Q[sqrt(2)]; three points suffice.
    for t in map(F, [0,1,2]):
        assert charge_bound(t+2) == (F(185,128)+F(7,4)*t+F(3,8)*t*t, -1-F(3,4)*t)
    assert (F(185,128)-F(3109,100000))**2 > 2 and F(7,4)**2 > 2*F(3,4)**2
    for k in range(1,26):
        shell(k,F(10**8))
    assert shell(2,F(402)) == F(31,2)
    print(f"Hydride trial energy {energy}, rigorous convexity margin {-F(1,2)-energy} hartree.")
    print("Three exact evaluations verify the quadratic identity over Q[sqrt(2)].")
    print("Helium constant exceeds 0.03109 hartree; the linear and quadratic coefficients are positive.")
    print("Closed-shell direct sums agree for k=1,...,25; at N=10, Z=402 the margin is 31/2 hartree.")


if __name__ == "__main__":
    main()
