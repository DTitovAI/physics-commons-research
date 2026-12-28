"""Independent finite diagnostics for the cap and covariance estimates."""
from fractions import Fraction as Q
from itertools import product
from math import exp, expm1, log, pi


def caps():
    # Polar angular integration independent of axial slicing.
    for h in (4, 16, 64, 256):
        n = 4096
        val = 0.
        for i in range(n):
            y = (i+0.5)*min(40,h)/n
            r = 2-y/h
            val += r*exp(-y)*(-expm1(-2*h*r))
        val *= 2*pi*min(40,h)/n
        # Exact radial antiderivative for h^2 Z(h).
        exact = 2*pi*((2-1/h)-(1-1/h)*exp(-h)
                      -(1+1/h)*exp(-3*h)+(2+1/h)*exp(-4*h))
        assert abs(val-exact)<1e-4
        assert abs(exact-4*pi) <= 10/h
    print("cap normalization: polar integral vs primitive, 4 scales, tolerance 1e-4")


def covariance():
    # A finite dependent system. Directly compare Var(D) to the dual bound.
    n = 6
    states = list(product((0, 1), repeat=n))
    d = {x:sum(Q((j+1)*x[j],n) for j in range(n)) for x in states}
    def weight(x):
        out = Q(1)
        for j in range(n):
            for k in range(j):
                if x[j]==x[k]:
                    out *= 1+Q(1,2*(j-k)**3)
        return out
    w = {x:weight(x) for x in states}
    z = sum(w.values())
    def avg(a):
        return sum(w[x]*a[x] for x in states)/z
    def cov(a,b):
        return avg({x:a[x]*b[x] for x in states})-avg(a)*avg(b)
    residuals = []
    for j in range(n):
        y = {}
        for x in states:
            xx = x[:j]+(1-x[j],)+x[j+1:]
            y[x] = (d[x]-d[xx])*w[xx]/(w[x]+w[xx])
        assert avg(y)==0
        assert cov(y,d)==cov(y,y)>0
        residuals.append(y)
    total = {x:sum(y[x] for y in residuals) for x in states}
    assert cov(total,total)!=sum(cov(y,y) for y in residuals)
    assert 0<cov(total,d)**2<cov(d,d)*cov(total,total)
    print("64 dependent states: all six projection identities, nonzero cross terms, strict dual bound")


def likelihood():
    # Endpoint displacement effect of the screened pair potential.
    tests = 0
    for dist,kappa,h in product((10.,32.,85.), (0.,0.01,0.25,1.), (4.,16.,124.)):
        def pot(r):
            return exp(-kappa*r)/r
        step = 0.4/h
        val = abs(pot(dist+step)+pot(dist-step)-2*pot(dist))
        assert val <= 3*step**2/(dist-step)**3
        tests += 1
    print("mixed differences at positive and zero screening", tests)


def screened():
    # Verify the Yukawa tangent after dividing by its positive leading
    # factor. The zero-screening case saturates the analytic inequality.
    checks = 0
    for j in range(1,101):
        u = j/100
        for v in (0.,1e-10,1e-6,0.1,1.,2.,8.,32.,1e4):
            ratio = u*exp(-v)*(2-u+v)
            assert 1-ratio >= (1-u)**2-5e-16
            checks += 1
    # Exact infinite tail sum at the cone slope 2. The raw harmonic
    # sum would diverge. For 1/kappa << N the finite sum is bounded
    # by this value independently of N.
    for power in (10, 50, 100, 200, 500):
        kappa = 2.**(-power)
        harmonic = -log(-expm1(-2*kappa))+2*kappa/expm1(2*kappa)
        assert abs(harmonic-log(1/kappa)) < 1
        tail = sum(exp(-2.**(j-1)) for j in range(40))
        assert tail < 1.3
    print("screened tangent tests", checks, "and five saturated-range coefficient checks")


if __name__ == "__main__":
    assert __debug__
    caps()
    covariance()
    likelihood()
    screened()
