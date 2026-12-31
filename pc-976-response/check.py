"""Exact scalar checks. None of the samples substitutes for a PDE estimate."""
from fractions import Fraction as F
from math import pi, sqrt


def H(a, x):
    return (a*a+(x-a)*abs(x-a))/2


def X(a, u, v, beta):
    if u <= v:
        return u
    w = v*((u+v-2*a)/(u+v+2*a))**2
    return u - (u-v)**2/(u-v+beta*w)


def run():
    count = 0
    for i in range(-16, 17):
        t = F(i, 17)
        a, b = (1+t*t)/(1-t*t), 2*t/(1-t*t)
        assert a*a-b*b == 1
        # Unscaled spherical boost (1,-t) on (chi,Gamma chi).
        assert 1+b*t == a and -b+t == -a*t
        assert (1-t*t)/(1+t*t) == 1/a
        for n in range(-24, 25):
            k = a*F(n, 24)
            u, v = a-k, a-abs(k)
            target = (1+b*b-k*k)/2
            assert H(a,u) == (1+b*b-k*abs(k))/2
            for beta in [F(1), F(1,2), F(1,1000)]:
                assert H(a,X(a,u,v,beta)) == target
                count += 1
    print('Exact round readings over both orientations and three beta values:', count)
    samples = 0
    for n in range(1, 25):
        s = F(1)+F(n,5)
        for j in range(2, 21):
            eta = F(1, 2**j)
            k = s-eta
            b2 = s*s-1
            flat = (eta-2*s, eta-2*s, eta, eta, eta, eta)
            sphere = (-k-s, -k-s, -k+s, -k+s, s-abs(k), s-abs(k))
            assert sphere == flat
            assert 3*(1-k*k+b2)>0
            assert H(s,eta)==(1+b2-k*k)/2
            assert H(s,eta)-H(F(1),eta)==eta*(s-1)
            assert H(F(1), eta)/eta == 1-eta/2
            samples += 1
    print('Symbolic-scale test tuples at R=1 (no computed ellipsoid spectrum):', samples)
    print('Aspect ratio 100, analytic slope lower bound, rounded: %.6f' % (sqrt(100*pi)/8))
    assert H(F(1),F(2)) == 1 and X(F(1),F(2),F(0),F(1)) == 0
    # Right jet at a crossing. This algebraic path has a prescribed slope.
    for a in [F(1),F(5,4)]:
        u0, c = F(3,2), F(2,3)
        w0=u0*((u0-a)/(u0+a))**2
        for beta in [F(1),F(1,2)]:
            d = F(1,2**48)
            u,v = u0+d, u0+(1-c)*d
            jet=(H(a,u)-H(a,X(a,u,v,beta)))/(d*d)
            assert abs(jet - (u0-a)*c*c/(beta*w0)) < F(1,10**9)
    print('Crossing coefficients for two scales and two interpolations: OK')
    for i in range(1,31):
        E=F(i,10)
        for j in range(31):
            p=E*F(j,30)
            for tau in [F(1,10),F(1),F(10)]:
                pp=p/(1+tau*E*E)
                assert pp<E and p-pp <= tau*E**3
    print('Strict mass and cubic difference checks:',30*31*3)


if __name__ == '__main__':
    run()
