"""Algebra and oscillator tests for PC-91689. Python 3.9+, standard library."""
from fractions import Fraction as Q
from math import sqrt, pi, exp, log, cos, atan, fsum

assert __debug__
def exact():
    gauss = 0
    modes = 0
    for i in range(65):
        t = Q(i,64)
        lam = (1-t*t)/(1+t*t)
        V = (1+t*t)/4
        assert (1+t*t)/4 - t*t/4 == Q(1,4)
        assert 1/V == 4/(1+t*t) and t*t/(4*V)+lam == 1/(1+t*t)
        if t:
            delta = t/2
            assert t*(delta+1/(4*delta)) == 2*V
        for k in (Q(1,8),Q(3,4),Q(1),Q(5,4),Q(9)):
            for s in (Q(-3),Q(-1,2),Q(0),Q(1,3),Q(5)):
                a = (Q(1,4)+(s+t*k/2)**2)/k
                b = (Q(1,4)+(s-t*k/2)**2)/k
                assert a*b == ((Q(1,4)+s*s-(t*k/2)**2)/k)**2+t*t/4
                if t*k <= 1:
                    slope = -(1-(t*k)**2)/(k*(1+(t*k)**2))+lam
                    assert (k-1)*slope >= 0
                    assert a*b >= ((1/k+t*t*k)/4)**2
                gauss += 1
        for m in range(3,101):
            assert (2*m+1)*2/(1+t*t)-(1+lam)-4 >= 2
            modes += 1
    print("rational Gaussian checks",gauss,"gap checks",modes)
    # Without tangent removal the coarse estimate fails at t=1.
    assert 2*1*(1+0)-4 < 0

def herm(n,x):
    a,b = 1.,x
    for j in range(1,n):
        a,b = b,(x*b-sqrt(j)*a)/sqrt(j+1)
    return b

def entropy_samples():
    # Initial mode U_{-t/2} h_m, h_0 proportional to exp(-x^2).
    # At the two observations the relative mode phases are +/- m atan(t).
    # Integrate the two entropies directly in standard normal coordinates.
    # The test uses the penalized functional, not K=1 on the perturbation.
    n = 18000
    dy = 28/n
    eps = 0.0002
    a = sqrt(1-eps**2)
    worst = 0.
    missing = 0.
    count = 0
    for m in (3,4,5,6):
        grid = []
        for i in range(n):
            y = (i+0.5)*dy-14
            grid.append((herm(m,y),exp(-y*y/2)/sqrt(2*pi)))
        for t in (0.,1.e-6,0.15,0.55,0.92,1.-1.e-7,1.):
            V = (1+t*t)/4
            lam = (1-t*t)/(1+t*t)
            for phase in (0.,pi/4,pi/2):
                radial = [cos(phase+s*m*atan(t)) for s in (-1,1)]
                expected = 2*m*(1+lam)-2*sum(x*x for x in radial)
                hs = []
                for c in radial:
                    D = (w*((a+c*eps*h)**2+(1-c*c)*(eps*h)**2) for h,w in grid)
                    hs.append(fsum(-u*log(u/sqrt(V)) for u in D if u>0)*dy)
                diff = (sum(hs)-log(2*pi*exp(1)*V))/eps**2
                actual = diff+2*m*lam
                worst = max(worst,abs(actual-expected))
                missing = max(missing,abs(diff-expected))
                assert expected >= 2-1e-12
                count += 1
    print("entropy quadratures",count,"max second-order discrepancy %.7g" % worst)
    print("max discrepancy dropping kinetic term %.7g" % missing)
    assert worst < 0.05 and missing > 10

if __name__ == "__main__":
    exact()
    entropy_samples()
