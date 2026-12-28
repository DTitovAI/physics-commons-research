"""Separate tests of the hidden score, wrapping and tilt estimates."""
from itertools import product
from fractions import Fraction as Q
from math import cos, exp, pi, sqrt


def step(state, hit):
    return state + 1 if hit else max(0, state - 1)


def reward(n, k, start, prob):
    values = [Q(k**(2*j)) for j in range(n+start+1)]
    for _ in range(n):
        values = [prob*values[i+1]+(1-prob)*values[max(i-1, 0)]
                  for i in range(len(values)-1)]
    return values[start]


def test_tree():
    count = 0
    for n in range(1, 14):
        for hits in product((0, 1), repeat=n):
            a, b, alive = 0, 1, True
            for hit in hits:
                a, b = step(a, hit), step(b, hit)
                alive = alive and b > 0
            assert b-a == int(alive)
            if alive:
                assert 2*sum(hits) >= n
            count += 1
    print("coupled paths", count)
    # Factor K^4 must allow a two-step difference even at the last level.
    k = 16
    for n in range(13):
        vals = [reward(n, k, j, Q(1,2*k)) for j in range(9)]
        for j in range(7):
            assert vals[j] <= vals[j+2] <= k**4 * vals[j]
        if n == 0:
            assert vals[2] > k**2 * vals[0]
    print("suffix ratios through height 12 verified, K^2 would fail")


def test_wrapping():
    # Direct image sums versus the Fourier form at displaced means.
    for s in (0.25, 0.5, 1., 2.):
        for x in (0., 0.13, 0.38, 0.5, 0.985):
            direct = sum(exp(-0.5*((j+x)/s)**2) for j in range(-32,33))/(sqrt(2*pi)*s)
            fourier = 1+2*sum(exp(-2*pi*pi*s*s*j*j)*cos(2*pi*j*x) for j in range(1,32))
            assert abs(direct-fourier) < 2e-14
    print("wrapped Gaussian: 20 image/Fourier comparisons, tolerance 2e-14")
    # Sanity check the posterior covariance formula for F=1+c*cos(omega*x).
    # Compare tilted-noise moments against the analytic log derivative.
    tests = 0
    for a, r, w, y in product((.02,.42,.8), (1.,11.), (.01,1.,4.), (-8.,.4,4.)):
        var = 1-a*a
        d = a*a*r*r+var
        b, s = a*r*r/d, sqrt(r*r*var/d)
        from math import sin
        amp = 0.87*exp(-0.5*w*w*s*s)
        z = w*b*y
        h = 1+amp*cos(z)
        e1 = -amp*w*s*sin(z)/h
        e2 = (1+amp*(1-(w*s)**2)*cos(z))/h
        hess = 1/d+(b/s)**2*(1-e2+e1*e1)
        analytic = 1/d+(b*w)**2*(amp*cos(z)/h+(amp*sin(z)/h)**2)
        assert abs(hess-analytic) < 1e-11
        tests += 1
    print("OU curvature identity:", tests, "tests, tolerance 1e-11")


def product_case():
    # Separate check of the normalization of each periodic coordinate.
    # Exact characteristic function of a Gaussian vs a uniform phase integral.
    from cmath import exp as cexp
    from math import log, tanh
    tests = 0
    for k in (1, 2, 3, 4, 5):
        h = 4**k
        phases = [0.71*(j+1) for j in range(k)]
        coeff = {0:1+0j}
        for j in range(k):
            nxt = {}
            freq = h//(4**(j+1))
            for a,v in coeff.items():
                for c in (0, 1, -1):
                    w = 1 if c == 0 else 0.25*cexp(1j*c*phases[j])
                    nxt[a+c*freq] = nxt.get(a+c*freq, 0j)+v*w
            coeff = nxt
        assert coeff[0] == 1
        for relative_s in (.2, .5, 1, 100):
            ct = sum(v*exp(-2*pi*pi*(j*relative_s)**2) for j,v in coeff.items())
            assert abs(ct.imag)<1e-12
            assert abs(ct.real-1) <= 1/relative_s
            if relative_s==.2:
                assert abs(ct.real-1)>.001
            tests += 1
    print("periodic product: Gaussian normalizers from Fourier expansion", tests)
    # Auxiliary shell suppression, and the conditional mass normalization.
    for n,k in ((12,3),(21,6),(64,11)):
        d_aux = n*(100*4**k)**2   # smallest choice B=1 for this test
        assert n*k*(log(2)-4)<log(.01)
        assert log(3)+n*k*log(2) < d_aux/4
        assert 1-32/d_aux-.02>.9
    # Deliberately different unnormalized weights at the same set of points.
    vals = (Q(0),Q(1,8),Q(3,2),Q(9,4))
    normalizer = sum(vals)/4
    for sign in (-1,1):
        zpos = sum(1+(1+Q(sign,4))*v/normalizer for v in vals)/4
        zneg = sum(1+(1-Q(sign,4))*v/normalizer for v in vals)/4
        assert zpos+zneg == 4
        assert Q(1,10) < abs(log(float(zpos/zneg))) < 1
        assert 1+normalizer != 2
    print("auxiliary gate inequalities, exactly common mass and two distinct biases verified")


if __name__ == "__main__":
    assert __debug__
    test_tree()
    test_wrapping()
    product_case()
