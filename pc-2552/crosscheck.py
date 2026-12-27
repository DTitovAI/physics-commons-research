"""Separate free-flight and scale diagnostics. No imports from the jet test."""
import cmath
import math

def transverse(P, s, x):
    t = s/P
    w = 4+2j*P
    z = 1+1j*t*w
    return cmath.exp(-w*x*x/(2*z))/cmath.sqrt(z)

def factored(P, s, x):
    a = 1-2*s
    t = s/P
    z = 1+4j*t/a
    phase = 1 if a > 0 else -1j
    return (phase*cmath.exp(-1j*P*x*x/a)/math.sqrt(abs(a))
            *cmath.exp(-2*(x/a)**2/z)/cmath.sqrt(z))

def kernel(P, s, x):
    # Direct quadrature of the original kernel with a chirped Gaussian.
    t = s/P
    n, left, step = 32768, -5, 10/32768
    values = []
    for j in range(n+1):
        r = left+step*j
        v = cmath.exp(-2*r*r+1j*((x-r)**2/(2*t)-P*r*r))
        values.append(v * (1 if j in (0,n) else 4 if j%2 else 2))
    return (math.fsum(z.real for z in values)+1j*math.fsum(z.imag for z in values)
            )*step/3/cmath.sqrt(2j*math.pi*t)

def main():
    assert __debug__
    a = b = n = 0
    for P in (5, 19, 64):
        for s in (0.25, 0.49, 0.5, 0.51, 1.0, 1.125):
            for x in (0.0, 0.0625):
                ref = transverse(P,s,x)
                a = max(a,abs(kernel(P,s,x)-ref))
                if s != 0.5:
                    b = max(b,abs(factored(P,s,x)-ref))
                    assert abs(ref) <= abs(1-2*s)**(-0.5)+1e-12
                n += 1
    assert a < 1e-10 and b < 1e-10
    print('Free transverse Gaussian: quadrature through focus and lens phases on both sides,',
          n, 'samples, errors below 1e-10')
    for j in (5, 10, 15, 20, 25, 30):
        P = 2**j
        c, C0 = math.sqrt(1.02), 141.0  # sample clock constants
        v = math.sqrt(P**2*c*c+C0)
        eps, s = 2*math.pi/(c*v), P*c/v
        assert 0.5 < s <= 1 and 1-s <= C0/(2*(c*P)**2)+1e-15
        ratio = eps*c*P**3/(2*v*v)
        assert abs(ratio-math.pi*(P/v)**3)<1e-13
    print('Post-caustic clock and epsilon normalization: 6 passed')
    # Two plane waves with amplitudes 1 and r. The current is P*(1-r*r).
    count = 0
    for r in (0.125, 0.2, 0.25, 1.0):
        for k in range(80):
            t = (k+0.5)*2*math.pi/80
            u = (1-r)**2+4*r*math.cos(t/2)**2
            d = 4*r*math.sin(t)
            e = -8*r*math.cos(t)
            f = -16*r*math.sin(t)
            G = f/(2*u)-e*d/u**2+d**3/(2*u**3)
            alt = -2*(1-r*r)**2*d/u**3
            assert abs(G-alt) < 2e-9
            if r == 1:
                assert alt == 0
            else:
                assert abs(alt) > 1e-4
            count += 1
    print('Two plane waves: density vs conserved-current formula,', count,
          'passed including the equal-amplitude failure control')

if __name__ == '__main__':
    main()
