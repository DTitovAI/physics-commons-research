"""Exact time-jet check. Lambda is the signed curl eigenvalue, k is wave number."""
from fractions import Fraction as Q

def compare(k, lam, length, order=18):
    # One transverse helicity or a longitudinal mode. In the latter
    # case div D = rho and -grad rho = k^2 D.
    longitudinal = lam == 0
    b0 = Q(0) if longitudinal else Q(-3, 5)
    e0 = Q(2, 3)
    j = [Q((-1)**n*(3*n+1), n+2) for n in range(order+3)]
    a = length**2
    # Direct differentiation of B'=-curl E, D'=curl H-j,
    # H=B+a(B''+k^2 B), E''=(D-E)/a-k^2 E.
    e, b, d = [e0, lam*b0-j[0]], [b0], [e0]
    for n in range(order):
        b.append(-lam*e[n])
        h = b[n] + a*(-lam*e[n+1]+k*k*b[n])
        d.append(lam*h-j[n])
        e.append((d[n]-e[n])/a-k*k*e[n])
    # Independent Maxwell minus massive split.
    m, g = [e0], [b0+a*lam*j[0]]
    x, y = [Q(0), a*lam**2*j[0]], [a*lam*j[0], Q(0)]
    for n in range(order):
        m.append(lam*g[n]-j[n])
        g.append(-lam*m[n])
        source = (k*k*m[n] if longitudinal else 0) - j[n+1]
        x.append(source-(1/a+k*k)*x[n])
        y.append(lam*j[n]-(1/a+k*k)*y[n])
    assert d == m
    assert e == [m[n]-x[n] for n in range(order+1)]+[lam*g[order]-j[order]-x[order+1]]
    assert b == [g[n]-y[n] for n in range(order+1)]
    assert all(y[n+1]+lam*x[n] == 0 for n in range(order+1))
    if lam:
        # Leaving out the magnetic shift changes H(0) and E'(0) in the split.
        assert b0 != g[0] and lam*b0-j[0]-x[1] != e[1]

if __name__ == "__main__":
    assert __debug__
    cases = {(k,l,h) for k in (0,1,7,1000) for l in (0,-k,k)
             for h in (Q(1),Q(1,10),Q(1,127))}
    for case in sorted(cases):
        compare(*case)
    print(len(cases), "exact jet tests passed through order 18")
    print("Longitudinal, zero and both transverse modes included")
