"""Continuous-sphere Fermi occupation test, with exact rational decisions.

requires sympy; the optional numeric reconstruction also uses numpy
"""

import sympy as sp


H = sp.symbols("h", real=True)


def rational(value):
    if isinstance(value, (float, sp.Float)):
        raise ValueError("pass integers, fractions or rational strings for an exact decision")
    return sp.Rational(value)


def parameters(m, j, v):
    mass = rational(m)
    flux = tuple(map(rational, j))
    boost = tuple(map(rational, v))
    if len(flux) != 3 or len(boost) != 3 or sum(x*x for x in boost) >= 1:
        raise ValueError("supply three components and a strictly subluminal boost")
    return mass, flux, boost


def residual(m, j, v):
    center = H**2 - sp.Rational(2, 3)*H**3
    radius = H**2 + m*(1 - 2*H)
    return sp.Poly(radius**2-sum((x-center*y)**2 for x, y in zip(j, v)), H,
                   domain=sp.QQ)


def nonnegative(poly):
    """Sign immediately to the right of 0, then all odd-multiplicity interior roots."""
    if poly.is_zero:
        return True
    first = next(c for c in reversed(poly.all_coeffs()) if c)
    if first < 0:
        return False
    for factor, multiplicity in poly.sqf_list()[1]:
        if multiplicity % 2 == 0:
            continue
        for x in (0, 1):
            if factor.eval(x) == 0:
                factor = factor.exquo(sp.Poly(H-x, H, domain=sp.QQ))
        if factor.degree() > 0 and factor.count_roots(0, 1):
            return False
    return True


def contains(m, j, v):
    """Necessary and sufficient for all rational inputs, also on the boundary."""
    m, j, v = parameters(m, j, v)
    if not 0 <= m <= 1:
        return False
    if m == 0 or m == 1:
        return all(x == m*y/3 for x, y in zip(j, v))
    return nonnegative(residual(m, j, v))


def reconstruct(m, j, v, bits=40):
    """Certified scaling bracket on the radial boundary; numerical cap for quadrature.

    The boundary is j0 + s*(j-j0), s in [s_inside,s_outside].
    Increase bits for fine features. Equality tests use exact arithmetic throughout.
    """
    import numpy as np

    m, j, v = parameters(m, j, v)
    if bits < 4:
        raise ValueError("use at least four bisection steps")
    if not contains(m, j, v):
        raise ValueError("these moments have no Pauli-bounded angular occupation")
    j0 = tuple(m*x/3 for x in v)
    if j == j0:
        return {"constant": float(m), "weight": 0.0, "normal": np.array([0., 0., 1.]),
                "level": 0.0, "scaling": None}
    delta = tuple(x-y for x, y in zip(j, j0))

    def on_ray(s):
        return tuple(a+s*b for a, b in zip(j0, delta))

    lo, hi = sp.Integer(1), sp.Integer(2)
    while nonnegative(residual(m, on_ray(hi), v)):
        lo, hi = hi, 2*hi
    for _ in range(bits):
        mid = (lo+hi)/2
        if nonnegative(residual(m, on_ray(mid), v)):
            lo = mid
        else:
            hi = mid
    estimate = (lo+hi)/2
    at_boundary = on_ray(estimate)
    poly = residual(m, at_boundary, v)
    candidates = [sp.Integer(0), sp.Integer(1)]
    for (left, right), _ in poly.diff().intervals(eps=sp.Rational(1, 2**(bits+16)),
                                                 inf=0, sup=1):
        candidates.append((left+right)/2)
    h = min(candidates, key=poly.eval)
    b = h*h-2*h**3/3
    # Subtract in rational arithmetic before converting the direction to floats.
    radius = h*h+m*(1-2*h)
    direction = np.array([float((x-b*y)/radius) for x, y in zip(at_boundary, v)])
    direction /= np.linalg.norm(direction)
    weight = float(1/estimate)
    return {"constant": float((1-1/estimate)*m), "weight": weight, "normal": direction,
            "level": float(1-2*h), "scaling": (lo, hi)}


def moments(model):
    """Normalize by 4 pi and return J, H, K and Q of the reconstructed occupation."""
    import numpy as np

    t, e = model["level"], model["normal"]
    w, base = model["weight"], model["constant"]
    a0, a1, a2, a3 = [(1-t**(k+1))/(2*(k+1)) for k in range(4)]
    transverse = np.eye(3)-np.outer(e, e)
    symmetric = (np.einsum("i,jk->ijk", e, transverse)
                 + np.einsum("j,ik->ijk", e, transverse)
                 + np.einsum("k,ij->ijk", e, transverse))
    second = base*np.eye(3)/3 + w*(a2*np.outer(e, e)+(a0-a2)*transverse/2)
    third = w*(a3*np.einsum("i,j,k->ijk", e, e, e)+(a1-a3)*symmetric/2)
    return base+w*a0, w*a1*e, second, third
