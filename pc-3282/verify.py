"""Exact rational certificate for the TE square in proof.md. Standard library."""
from fractions import Fraction as Q
from math import isqrt


def root_up(x, digits=10):
    """Enclose a nonnegative square root from above, without floats."""
    scale = 10**digits
    t = isqrt((scale**2*x.numerator)//x.denominator)
    y = Q(t, scale)
    if y*y < x:
        y += Q(1, scale)
    assert y*y >= x and (y == 0 or (y-Q(1, scale))**2 < x)
    return y


def show(q, up=True, digits=9):
    """Decimal rounding with a specified direction."""
    scale = 10**digits
    n = -((-q*scale)//1) if up else (q*scale)//1
    assert (Q(n, scale) >= q) if up else (Q(n, scale) <= q)
    return f"{n//scale}.{n%scale:0{digits}d}"


def atan_bounds(d, n=12):
    # Even number of alternating terms. The next is positive.
    assert n % 2 == 0 and d > 1
    lo = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(n))
    return lo, lo + Q(1, (2*n+1)*d**(2*n+1))


def certificate():
    # Machin identity pi = 16 atan(1/5) - 4 atan(1/239).
    pi_up = 16*atan_bounds(5)[1] - 4*atan_bounds(239)[0]
    assert pi_up < Q(355, 113)
    radius = pi_up*root_up(Q(1, 2))
    kappa = Q(1, 50)
    kR = kappa*radius
    y = root_up(1+kR*kR)
    b = 3*y
    a = 1
    d = kR
    c = root_up(1+(d/a)**2)
    t = 1+root_up(Q(2))
    L, D = 12, 16
    local_hs2 = Q(0)
    count = 0
    for n in range(1, L+1):
        for m in range(1, L+1):
            s = n*n+m*m
            if s > L*L:
                continue
            # Orthogonal basis (e,Ae) with Gram diag(1,s).
            # Verify each 2 by 2 inverse and the dual norm of its electric row.
            operator = ((-1, s), (1, -1))
            inverse = ((Q(1, s-1), Q(s, s-1)), (Q(1, s-1), Q(1, s-1)))
            for j in (0, 1):
                for k in (0, 1):
                    assert sum(operator[j][l]*inverse[l][k] for l in (0, 1)) == int(j == k)
            row2 = inverse[0][0]**2 + inverse[0][1]**2/s
            assert row2 == Q(1+s, (s-1)**2)
            assert s >= 2
            # Verify positivity of T bound uniformly by monotonicity.
            assert s*t*t >= (t+1)**2
            mass = 4*pi_up**4*n*n*m*m/(9*D**6)
            local_hs2 += mass*row2
            count += 1
    assert count == 98
    loss = root_up(local_hs2)
    eta = kR*t + 2*y*loss
    numerator = 1-c*(eta+b/L)
    denom = 1+ c*(t+Q(1, L))
    gamma = numerator/denom
    perturb = Q(3, 20)
    assert numerator > 0 and gamma > Q(154, 1000)
    assert gamma/y > perturb
    assert 1 > perturb
    norm_gap = (gamma-y*perturb)/(3+perturb)
    assert norm_gap > Q(1, 1000)
    print(f"modes: {count} positive integer pairs, {4*count} low test columns")
    for label, q in (("||Y||", y), ("||V||", b), ("off-diagonal", d),
                     ("C", c), ("||T||", t), ("patch loss", loss), ("residual", eta)):
        print(f"{label} <= {show(q)}")
    print(f"continuum gap for B >= {show(gamma, False)}")
    print(f"strict radius for ||delta M||_infty >= {show(gamma/y, False)}")
    print(f"normalized gap along the path at radius 0.15 >= {show(norm_gap, False)}")
    print("All interval directions verified by integer arithmetic.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    certificate()
