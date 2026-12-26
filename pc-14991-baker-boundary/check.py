"""Finite diagnostics for the boundary projection and window exclusions.
Run using Python 3 without optimization. No simulation is used as proof.
"""
import cmath
import math

if not __debug__:
    raise RuntimeError("run without -O")


def project(k, a, phase, angle, degree):
    # B(z)=phase*z^k*(z-a)/(1-conj(a)*z). Taylor coefficients through degree.
    rate = a.conjugate()
    b = [0j] * (degree+1)
    if k <= degree:
        b[k] = -a * phase
    for i in range(k+1, degree+1):
        b[i] = phase*(1-abs(a)**2)*rate**(i-k-1)
    power = [1] + [0j]*degree
    value = 0j
    wrong = 0j
    for j in range(1, degree+1):
        power = [sum(power[l]*b[i-l] for l in range(i+1))
                 for i in range(degree+1)]
        factor = cmath.exp(1j*j*angle)
        value += power[-1].conjugate()*factor
        wrong += power[-1]*factor
    return value, wrong


def preimages(k, a, phase, angle):
    # Compute inverse branches by bisection in a continuous angle lift,
    # independently weighting by the reciprocal angular derivative.
    def lift(x):
        z = cmath.exp(1j*x)
        return cmath.phase(phase)+(k+1)*x-2*cmath.phase(1-a.conjugate()*z)
    start = math.ceil((lift(0)-angle)/math.tau)
    roots = []
    for l in range(start, start+k+1):
        target = angle+l*math.tau
        lo, hi = 0.0, math.tau
        for _ in range(72):
            mid = (lo+hi)/2
            if lift(mid) < target:
                lo = mid
            else:
                hi = mid
        z = cmath.exp(1j*(lo+hi)/2)
        weight = 1/(k+(1-abs(a)**2)/abs(z-a)**2)
        assert abs(phase*z**k*(z-a)/(1-a.conjugate()*z)-cmath.exp(1j*angle)) < 1e-11
        roots.append((z, weight))
    assert abs(sum(w for _,w in roots)-1) < 1e-11
    return roots


tested = 0
negative = 0
for k in (1,2,3,6):
    for a in (0.31+0.29j, -0.6+0.7j, -0.83j):
        phase = cmath.exp(0.52j)
        for angle in (0.05, 1.3, 3.08, 5.9):
            roots = preimages(k,a,phase,angle)
            for d in range(1,10):
                direct = sum(z**d*w for z,w in roots)
                exact,wrong = project(k,a,phase,angle,d)
                assert abs(direct-exact) < 1e-10
                negative += abs(direct-wrong) > 1e-4
                tested += 1
assert negative > 40
print("PASS boundary conditional modes", tested, "missing conjugations detected", negative)

# A dilation plus translation has a fixed exceptional real coordinate.
for A,b in ((2,3),(3,-2)):
    c = b//(A-1)
    x,y = 0,1
    for _ in range(35):
        assert x-y*c == -c
        assert x+y*(1-c) == y-c
        x,y = A*x+b,A*y
# Parabolic model y_n=n+1 and x_{n+1}-x_n=+/-y_n.
for sign in (-1,1):
    x = lambda n: sign*n*(n+1)//2
    for n in range(20,200):
        assert abs(x(n+12)-x(n)) > 5*((n+1)+(n+13))
print("PASS two affine fixed-coordinate exclusions and both parabolic directions")
