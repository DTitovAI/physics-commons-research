# Exact correlation controls, then a finite spin ring check of (11).
from fractions import Fraction as Q
from itertools import product
from math import comb, exp, log, fsum
import json


def spatial():
    cases = 0
    for R in (1,2,3):
        d = 8*R
        for q in (32*R,32*R+1,33*R+5):
            s = q//2
            assert q-s >= d
            for x in (Q(0),Q(1,8),Q(1,2),Q(9,10),Q(999,1000),Q(1)):
                c = lambda t: x**(t-d)
                head = x**(q-s-d)*(1-x**s)**2
                assert 0 <= head <= 1-x**q
                for k in range(1,7):
                    gram = 2*c(k*q)-c(k*q-s)-c(k*q+s)
                    assert gram == -head*x**((k-1)*q)
                    cases += 1
    return cases


def finite_ring(n, L=8):
    # K(x,y) = exp(s*(xy+(x+y)/4)). Reflection positive for s >= 0.
    assert L % 2 == 0 and 2*(n+1) < L
    groups = {}
    for x in product((-1,1), repeat=L):
        action = sum(x[i]*x[i-1]+x[i]/2 for i in range(L))
        def p(sign,j):
            return sum(comb(n,k)*(x[sign*k]-j*x[sign*(k+1)])
                       for k in range(n+1))/(2**n)
        a,b = p(1,0),p(-1,0)
        c,d = p(1,1),p(-1,1)
        g = groups.setdefault(action,[0]*5)
        for i,v in enumerate([1,a,a*b,c,c*d]):
            g[i] += v

    def get(s):
        data = [(h,exp(h*s),v) for h,v in groups.items()]
        z = fsum(w*v[0] for h,w,v in data)
        def mu(i):
            return fsum(w*v[i] for h,w,v in data)/z
        def hit(i):
            return fsum(h*w*v[i] for h,w,v in data)/z
        def measure(i):
            m = mu(i)
            norm = mu(i+1)-m*m
            derivative = hit(i+1)-2*m*hit(i)+m*m*hit(0)-norm*hit(0)
            assert norm > 0
            return norm,derivative/norm
        a,da = measure(1)
        b,db = measure(3)
        return log(a/b)/2,(da-db)/2
    assert abs(get(0)[0]) < 1e-14
    upper,steps = 1.1,512
    val = fsum((1 if i in (0,steps) else 4 if i%2 else 2)*get(i*upper/steps)[1]
               for i in range(steps+1))*upper/(3*steps)
    assert abs(val-get(upper)[0]) < 1e-9
    return n


if __name__ == "__main__":
    print(json.dumps(dict(exact_spatial_gram_terms=spatial(),
                          action_ring_lengths=[finite_ring(n) for n in range(3)],
                          integrated_log_error_below=1e-9), sort_keys=True))
