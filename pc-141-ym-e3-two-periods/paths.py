"""Numerical cross-checks of the endpoint, recut and loss formulas."""
import json
from math import exp, log1p, fsum
from random import Random

def shape(G, x):
    return log1p(exp(-x*G))-x*log1p(exp(-G))

rng = Random(14103)
num = 0
for q in (2,3,4,7,15):
    for power in (1,2,3,11,50):
        for count in (1,2,4,10,100):
            for _ in range(20):
                L = power*q
                spectrum = [rng.uniform(.001,.6) for _ in range(count)]
                total = fsum(v**power for v in spectrum)
                scale = min(1,(.25/total)**(1/power))
                vs = [v*scale for v in spectrum]
                def f(t):
                    return log1p(fsum(v**t for v in vs))
                target = f(power)-f(L)/q
                lo, hi = 0., 5000.
                for j in range(70):
                    mid = (lo+hi)/2
                    if shape(mid,1/q) > target:
                        lo = mid
                    else:
                        hi = mid
                assert abs(shape(lo,1/q)-target) < 2e-13
                assert f(power) <= log1p(exp(-lo/q))+2e-13
                for m in (power, (power+L)//2, L):
                    for end in (L+1, 2*L, 5*L):
                        assert f(m)-m/end*f(end) <= shape(lo*end/L,m/end)+2e-13
                        num += 1

# The symmetric partition function 1+exp(-k times volume) is a two-level
# transfer trace under every recut. It saturates the original comparison.
recuts = 0
moves = 0
alpha = 68/125
for L in list(range(400,525))+[1000,10000,40000,40001,99999,1000003]:
    x = (68*L//125)/L
    assert .5415 <= x <= alpha
    h = L
    for G in (5.27887,5.27968,5.29271,5.32396,5.5,6,7,10,20,40):
        q = 1+1/L
        cost = lambda g: q*log1p(exp(-x*g))-x*log1p(exp(-q*g))
        for B in (1,200,L-1,L):
            k = G/(L*L*B)
            def F(t,a,b):
                return log1p(exp(-k*t*a*b))
            assert F(L*x,L+1,B)-x*F(L,L+1,B) <= cost(G)+1e-14
            recuts += 1
        y = G-3/h
        p = exp(-(alpha-1/h)*y)
        r = (1+p)*exp(-(1-alpha)*y)/(1+exp(-y))
        b = ((1+p)*log1p(p)/((alpha-1/h)*p)+y*r)/(1-r)
        assert b < 3
        for _ in range(2):
            assert G-b/L >= 5.25
            assert cost(G) <= shape(G-b/L,x)+2e-14
            G -= b/L
            moves += 1

rectangles = 0
for m in (400,401,425,511):
    for a in range(m, m+30):
        for b in range(m, m+30):
            sides = [m,m]
            for L in range(m,max(a,b)):
                old = 68*L//125
                assert old <= 68*(L+1)//125 <= L
                for i, target in enumerate((a,b)):
                    if sides[i] < target:
                        assert sides[i] == L
                        sides[i] += 1
            assert sides == [a,b]
            rectangles += 1
print(json.dumps(dict(endpoint_tests=num, recuts=recuts, matched_moves=moves,
                      rectangle_paths=rectangles), sort_keys=True))
