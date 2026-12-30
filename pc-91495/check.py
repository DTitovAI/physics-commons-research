"""Numerical stress test of the two-sided shot, not an interval certificate.
Python 3.9+, standard library. Time is in the fast coordinate.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product


def algebra():
    count = 0
    for i in range(1, 24):
        eta = F(i, 101)
        sigma = (5+eta)/3
        c, l = sigma+1, 2*sigma-2
        lam, d = l/4, eta/c
        u = 4*eta/(3*l+4*eta*lam)
        assert 2*l-c == eta
        assert (1+d+8*d*lam/3)*u == 8*d/3
        assert 8*(1-lam*u)/u == 8/eta+4
        for r, ang in product(range(1, 10), range(-7, 8)):
            B = 1-lam*u
            z = F(r, 19)
            L = ang*eta
            a, b = (z+L*L/(B*z))/2, (z-L*L/(B*z))/2
            assert a*a-b*b == L*L/B
            assert a >= abs(b)
            count += 1
    print("exact balance and valley tests", count)


def poly(a, h):
    v = a[-1]
    for x in reversed(a[:-1]):
        v = x+h*v
    return v


def shot(eta, step, order):
    c, l = (8+eta)/3, (4+2*eta)/3
    lam = l/4
    eps = 64*(-8/eta-4).exp()/eta
    mu = 4*eta/(3*l+4*eta*lam)
    B = 1-lam*mu
    root = B.sqrt()
    q0 = 4*B
    for _ in range(5):
        q0 = 4*B-eps*eps*(1-mu/q0)**2
    z = D(0)
    init = (q0, z, mu, mu, z, z, z)

    def wing(sgn):
        p, time = init, z
        h = sgn*step
        maxerr = z
        for _ in range(2000):
            q, w, y, m, S, area, fourth = series = [[v] for v in p]
            for k in range(order):
                j = k+1
                qq = sum(a*b for a, b in zip(q, reversed(q)))
                yq = sum(a*b for a, b in zip(y, reversed(q)))
                L = eps*(q[k]-m[k])/2
                q.append(2*w[k]/j)
                w.append((2*(q[k]-lam*yq)-3*qq/4-S[k]-2*c*eps*w[k]-eps*L)/j)
                y.append(2*eps*(q[k]-y[k])/j)
                m.append(c*eps*(q[k]-m[k])/j)
                S.append(eps*(l*yq/2-eta*qq/4+c*eps*L-c*S[k])/j)
                area.append(q[k]/j)
                fourth.append(qq/j)
            cross = sgn*poly(w, h) >= 0
            if cross:
                lo, hi = z, step
                for _ in range(155):
                    mid = (lo+hi)/2
                    if sgn*poly(w, sgn*mid) > 0:
                        hi = mid
                    else:
                        lo = mid
                h = sgn*(lo+hi)/2
            time += h
            p = tuple(poly(row, h) for row in series)
            Q, W, Y, M, energy, J1, J2 = p
            defect = W**2 + (eps*(Q-M)/2)**2 - Q*((1-lam*Y)*Q-Q**2/4-eps*c*W-energy)
            maxerr = max(maxerr, abs(defect)/(eps*eta)**2)
            assert Q > 0 and M > 0
            if cross:
                assert Q < eta**2 and abs(W) < eps*eta*D("1e-28")
                assert abs(energy)/(eps*eta) < D("1e-7")
                assert maxerr < D("1e-10"), maxerr
                assert abs(2*root*Q/(eps*M)-1) < D("1e-7")
                return time, J1, J2, Q, energy
        raise AssertionError("minimum not found")

    neg, pos = wing(-1), wing(1)
    time, area, fourth = [pos[i]-neg[i] for i in range(3)]
    error = root*time-(64*B*root/(eps*mu)).ln()
    assert abs(error) < D("1e-7"), error
    assert abs(area-8*root) < D("1e-7")
    assert abs(fourth-8*B*area/3) < D("1e-7")
    # A factor-of-two error on either wing must be detectable.
    assert abs(error+D(2).ln()) > D("0.6")
    return time, area, pos[3]/(eps*eta), neg[3]/(eps*eta)


if __name__ == "__main__":
    algebra()
    with localcontext() as ctx:
        ctx.prec = 83
        for a in ("0.24", "0.20"):
            p = shot(D(a), D("0.080"), 62)
            q = shot(D(a), D("0.075"), 64)
            assert max(abs(x-y) for x, y in zip(p,q)) < D("1e-11")
            print("eta", a, "duration, area, two scaled minima", *(f"{x:.9f}" for x in q))
        print("prefactor", format(D(8).exp()/4096, ".12f"))
        print("PASS. Finite shots at the leading parameter choice, before return adjustment.")
