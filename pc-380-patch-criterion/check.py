"""Exact and scalar diagnostics for width.md and examples.md."""
from fractions import Fraction as Q
from math import sqrt, cos, sin, pi
from cmath import exp

def kernel(s, n=4096):
    return sum(s*s*(1-z*z)/(1+s*s+2*s*z) for z in
               ((2*j+1)/n - 1 for j in range(n))) / (2*n)


def layer(u, v, e, d, w):
    k = w*sqrt(e)
    a, b = cos(k*d), 1j*sin(k*d)
    return a*u + b*v/sqrt(e), a*v + b*u*sqrt(e)


def error(n):
    # Exact normal-incidence propagator for n periods on length one.
    w, f, e1, e2 = 2.4, 0.35, 1, 9
    r = sqrt(e1*(1-f)+e2*f)
    u, v = 1, r
    for _ in range(n):
        u, v = layer(u,v,e2,f/n,w)
        u, v = layer(u,v,e1,(1-f)/n,w)
    ref = exp(1j*r*w)
    return max(abs(u-ref),abs(v-r*ref))


if __name__ == '__main__':
    a, b = Q(1), Q(9)
    A, e = (1/a+1/b)/2, (a+b)/2
    var = (a-b)**2/4
    assert A*e == Q(25,9) and e/A == 9 and var == 16
    X = Q(4,3)
    X2 = X-var/(3*b*4)
    assert X2 == Q(32,27) and 4*X2/(4+X2) == Q(32,35)
    print('Width example, squared relative bound:', 4*X/(4+X), 'to', 4*X2/(4+X2))
    for s in [0, .01, .1, .5, 1, 2, 10, 100]:
        v = kernel(s)
        assert v+1e-10 >= max(s*s/(3*(1+s*s)), min(1,s*s)/4)
        print('s=%g G=%.7f' % (s,v))
    assert abs(kernel(1)-1/4) < 1e-12
    from math import log
    for i in range(1,100):
        t = i/100
        factor = (1-t*t)/(8*t*t)
        exact = .25+factor*(1-(1-t*t)/(2*t)*log((1+t)/(1-t)))
        assert exact >= .25 and abs(exact-kernel(1/t, 16384 if t < .95 else 131072)) < 3e-6
    print('Inverse-radius checks: 99')
    err = [error(n) for n in [64,128,256,512,1024]]
    assert all(y < .52*x for x,y in zip(err,err[1:]))
    print('Stack endpoint errors, 64 to 1024 periods:', *(format(x,'.7f') for x in err))
    for i in range(1,16):
        for j in range(i+1,22):
            for x in (Q(i*i,2), Q(i*i), Q(j*j), Q(j*j+1)):
                assert (x-i*j)**2-(j-i)**2*x == (x-i*i)*(x-j*j) >= 0
    print('Outside-gap scalar identity passed.')
