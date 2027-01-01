"""Exact averaged integrals for a compact stream function. Python 3."""
from fractions import Fraction as F

# Pair of polynomials in u=y/L multiplying sin and cos of k(x+y).
def add(p, q):
    return tuple(x+y for x, y in zip(p, q))


def scale(p, a):
    return tuple(a*x for x in p)


def derivative(p):
    return tuple(j*p[j] for j in range(1, len(p)))+(F(0),)


def sq(p):
    # Integral of p^2 on [-1,1].
    return sum(2*x*y/(i+j+1) for i, x in enumerate(p)
               for j, y in enumerate(p) if (i+j) % 2 == 0)


def energy(field):
    return sum(sq(p) for v in field for p in v)/2


def test(n):
    t, L, k = n**12, n**5, F(1, n**4)
    phi = tuple(map(F, (1, 0, -3, 0, 3, 0, -1)))
    psi = (scale(phi, 1/k), scale(phi, 0))

    def dx(v):
        return scale(v[1], -k), scale(v[0], k)

    def dy(v):
        return tuple(add(a, scale(derivative(b), F(1, L))) for a, b in zip(dx(v), v))

    w = (dy(psi), tuple(scale(p, -1) for p in dx(psi)))
    div = tuple(add(a, b) for a, b in zip(dx(w[0]), dy(w[1])))
    assert energy([div]) == 0
    total = energy(w)
    transverse = energy([tuple(add(a, b) for a, b in zip(*w))])/2
    gradient = sum(energy([op(v) for v in w]) for op in (dx, dy))
    i0, i1, i2 = sq(phi), sq(derivative(phi)), sq(derivative(derivative(phi)))
    assert total == i0+i1/(2*(k*L)**2)
    assert transverse == i1/(4*(k*L)**2)
    assert gradient == 2*k*k*i0+4*i1/L**2+i2/(2*k*k*L**4)
    # S0 <= t^(-1/2), 1-exp(-y^2/(4t)) <= L^2/(4t).
    deficit_bound = 2*gradient+(F(L*L, 4*t)*total+2*transverse)/n**6
    scaled = n**8 * deficit_bound / total
    assert scaled <= 2*(2*i0+4*i1+i2/2)/i0+F(1, 4)+i1/(2*i0)
    return scaled


if __name__ == "__main__":
    sample = list(range(1, 101)) + [10**j for j in range(3, 16)]
    values = [test(n) for n in sample]
    print("Exact divergence, energy, transverse energy and gradient identities:", len(values))
    print("Largest t^(2/3) times certified upper bound in sample:", max(values))
    print("Polynomial test only. The general bounds are analytic.")
