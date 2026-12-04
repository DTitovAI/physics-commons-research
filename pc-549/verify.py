"""Independently synthesize and measure minimizers of the claimed domain fraction."""
import cmath
from math import acos, asin, pi, sqrt
from random import Random


def fraction(x, y):
    return max(0., 1-2*x-y/2-sqrt(y*(y+8*x))/2)


def doublet(x, y):
    if x == 1:
        return [(1., 1.)]
    sin2 = 1-(1-y)/(4*(1-x))
    product = (1-x)/(4*sin2)
    p = (1-sqrt(max(0., 1-4*product)))/2
    delta = 2*asin(sqrt(min(1., sin2)))
    return [(p, 1.), (1-p, cmath.exp(1j*delta))]


def minimizer(x, y):
    f = fraction(x,y)
    if f < 1e-14:
        return [(1., doublet(x,y))]
    third = [(1/3, cmath.exp(2j*pi*j/3)) for j in range(3)]
    domains = [(f, third)]
    if f < 1:
        c = sqrt(x/(1-f))
        h = acos(min(1., c))
        domains.append((1-f, [(.5, cmath.exp(1j*h)), (.5, cmath.exp(-1j*h))]))
    return domains


def intensities(domains):
    return tuple(sum(w*abs(sum(p*z**k for p,z in phases))**2 for w,phases in domains)
                 for k in (1,2))


def random_domains(rng):
    domains = []
    for _ in range(rng.randint(1,6)):
        count = rng.randint(1,5)
        raw = [(rng.random(), cmath.exp(2j*pi*rng.random())) for _ in range(count)]
        total = sum(p for p,z in raw)
        domains.append((rng.random(), [(p/total,z) for p,z in raw]))
    total = sum(w for w,phases in domains)
    return [(w/total, phases) for w,phases in domains]


if __name__ == '__main__':
    tests = 0
    for i in range(101):
        x = i/100
        ymin = max(0., 2*x-1)**2
        for j in range(101):
            y = ymin+(1-ymin)*j/100
            domains = minimizer(x, y)
            xx, yy = intensities(domains)
            assert max(abs(xx-x), abs(yy-y)) < 1e-10
            f_obs = sum(w for w, phases in domains if len(phases)>=3)
            assert abs(f_obs-fraction(x, y)) < 1e-10
            tests += 1
    rng = Random(549)
    for _ in range(5000):
        domains = random_domains(rng)
        x, y = intensities(domains)
        f_obs = sum(w for w, phases in domains if len(phases)>=3)
        assert max(0.,2*x-1)**2 <= y+1e-12
        assert fraction(x,y) <= f_obs+1e-12
    print(f'{tests} attained intensity pairs and 5000 independently sampled mixtures passed')
    print(f'Example x <= 0.32, y <= 0.01: f >= {fraction(.32,.01):.9f} (rounded)')
