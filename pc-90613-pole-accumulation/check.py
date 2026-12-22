"""Supplementary shooting checks in r, without the Liouville change of variable."""
import cmath
import math

if not __debug__:
    raise RuntimeError("enable assertions")


def integral(g, a, b):
    n = 4096
    dx = (b-a)/n
    return (g(a)+g(b)+math.fsum((2+2*(i % 2))*g(a+i*dx) for i in range(1, n)))*dx/3


def ball(d, ell, k):
    # Regular series evaluated at r=2 after removing the factor 2**ell.
    term = s = 1+0j
    ds = 0j
    for j in range(1, 80):
        term *= -k*k/(j*(ell+d/2+j-1))
        s += term
        ds += j*term
    assert abs(term) < 1.e-80 and abs(s) > 1.e-10
    return ell/2+ds/s


def case(d, eps, ke):
    p = (d-1)/2
    pole = math.sqrt(ke**2-.25)-.5j
    alpha = pole**2/(-2*pole-1j)

    def weight(r):
        return ((r+2-2*eps)/r)**(d-1)/(2-eps)**d

    length = integral(lambda r: math.sqrt(weight(r)), eps, 2)
    area = integral(lambda r: 1/(r*r*math.sqrt(weight(r))), eps, 2)

    def frequency(z):
        a = 1+1/z**2
        k = (cmath.sqrt(4*a*ke**2-1)-1j)/(2*a)
        assert abs(ke**2-k*k-1j*k-k*k/z**2) < 1.e-12
        return k

    def shoot(z, ell, steps):
        k = frequency(z)
        # Integrate W,W' directly with the shell coefficient evaluated from k.
        coeff = k*k/(ke**2-k*k-1j*k)
        lam = ell*(ell+d-2)

        def accel(r, w, v):
            return -(d-1)*v/r-(k*k+coeff*weight(r)-lam/(r*r))*w

        w, v = 0j, eps**(-p)*weight(eps)**.25
        dr = (2-eps)/steps
        for i in range(steps):
            r = eps+i*dr
            a1 = accel(r, w, v)
            v2 = v+.5*dr*a1
            a2 = accel(r+.5*dr, w+.5*dr*v, v2)
            v3 = v+.5*dr*a2
            a3 = accel(r+.5*dr, w+.5*dr*v2, v3)
            v4 = v+dr*a3
            a4 = accel(r+dr, w+dr*v3, v4)
            w += dr*(v+2*v2+2*v3+v4)/6
            v += dr*(a1+2*a2+2*a3+a4)/6
        return 2**p*weight(2)**(-.25)*(v-ball(d, ell, k)*w)

    samples = []
    for n in (16, 32, 64):
        free = (n+.5)*math.pi/length
        for ell in (0, math.isqrt(n)):
            lam = ell*(ell+d-2)
            center = free+(lam*area-ell/math.sqrt(weight(2)))/(2*length*free)
            x, z = center-.04, center
            steps = 192*(n+1)
            v = shoot(x, ell, steps)
            for _ in range(9):
                w = shoot(z, ell, steps)
                if abs(w) < 1.e-8:
                    break
                x, z, v = z, z-w*(z-x)/(w-v), w
            f = abs(shoot(z, ell, 2*steps))
            k = frequency(z)
            assert f < 2.e-5 and abs(z-center)*n < 8
            assert k.real < pole.real and k.imag > pole.imag
            assert abs((k-pole)*free**2/alpha-1) < .12
            assert all(abs(k-u) > 1.e-10 for u in samples)
            samples.append(k)
            print("d=%d n=%d ell=%d  |k-pole|=%.4e  n|z-center|=%.4f  fine residual < 2e-5" %
                  (d, n, ell, abs(k-pole), n*abs(z-center)))
    return len(samples)


if __name__ == "__main__":
    total = sum(case(*row) for row in ((2, .5, 2.), (3, .25, .72), (3, .93, 1.25)))
    print(total, "supplementary shooting tests, floating point only.")
    print("All tests passed.")
