"""Finite exact tests of the bracket, then independent integral checks."""
from itertools import product, combinations
from fractions import Fraction as Q
from collections import defaultdict
from math import log1p, exp, pi, fsum

assert __debug__
# Discrete surrogate. Three pairs of opposite edges in K4.
edges = tuple(range(6))
pairs = [(0, 1), (2, 3), (4, 5)]
worlds = list(product(range(3), repeat=6))
def cost(w):
    return min(w[i]+w[j] for i, j in pairs)
def avg(a):
    return Q(sum(a), len(a))
mu = avg([cost(w) for w in worlds])
var = avg([(cost(w)-mu)**2 for w in worlds])
def groups(S):
    out = defaultdict(list)
    for w in worlds:
        out[tuple(w[j] for j in S)].append(w)
    return out
def coal(S):
    return sum(Q(len(g), len(worlds))*(avg([cost(w) for w in g])-mu)**2
               for g in groups(S).values())
sets = [s for k in range(7) for s in combinations(edges, k)]
C = {s: coal(s) for s in sets}
# Each threshold is cost without e minus its opposite price.
def gain(w, e, x):
    t = min(w[i]+w[j] for i,j in pairs if e not in (i,j))-w[e ^ 1]
    return max(0, min(2, t)-x)
def increment(S, e):
    value = raw = Q(0)
    for g in groups(S).values():
        s = [avg([gain(w, e, x) for w in g]) for x in range(3)]
        d = Q(len(g), len(worlds))
        raw += d*avg([x*x for x in s])
        value += d*(avg([x*x for x in s])-avg(s)**2)
    return value, raw
totals = [Q(0)]*6
fails = 0
for S in sets:
    for e in edges:
        if e in S:
            continue
        v, uncentred = increment(S, e)
        assert v == C[tuple(sorted(S+(e,)))]-C[S]
        fails += uncentred != v
        totals[len(S)] += v
assert C[edges] == var and C[()] == 0 and fails
print('Discrete K4: mean', mu, 'variance', var)
print('All 192 conditional variance increments agree. Omitting centring fails in', fails)
# Exact covariance via retained edges vs the integral of the sensitivity.
from math import comb
def primitive(k, p):
    return sum((-1)**j * comb(5-k,j)*p**(k+j+1)/(k+j+1) for j in range(6-k))
for p in (Q(0), Q(1,4), Q(1,2), Q(3,4), Q(1)):
    cov = sum(C[S]*p**len(S)*(1-p)**(6-len(S)) for S in sets)
    integ = sum(totals[k]*primitive(k,p) for k in range(6))
    assert cov == integ
    print('Retained fraction', p, 'cost covariance', cov)
# Continuous uniform K4. Opposite sums independent, triangular on [0,2].
# Test E Y^r = 3 E T^(r+1)/(r+1) in unscaled prices.
# For price a and opposite b, P(edge chosen) is P(sum>a+b)^2.
# E T^m is also E[(min(two sums)-b)_+ clipped at 1]^m.
# Integrate polynomials in s=a+b via fractions.
def add(*ps):
    return [sum(p[i] for p in ps if len(p)>i) for i in range(max(map(len,ps)))]
def mul(a,b):
    return [sum(a[j]*b[i-j] for j in range(len(a)) if 0<=i-j<len(b))
            for i in range(len(a)+len(b)-1)]
def power(a,n):
    return [Q(1)] if n==0 else mul(a,power(a,n-1))
def scale(a,r):
    return [x*r for x in a]
def interval(p,a,b):
    return sum(Q(x)*(b**(i+1)-a**(i+1))/(i+1) for i,x in enumerate(p))
for r in (0,1,2,4,8):
    m = r+1
    root = th = Q(0)
    for i,surv in enumerate(([1,0,Q(-1,2)],[2,-2,Q(1,2)])):
        tail = mul(surv,surv)
        density = [-j*tail[j] for j in range(1,len(tail))]
        lo,hi = ([0],[0,1]) if i==0 else ([-1,1],[1])
        int_a = scale(add(power(hi,m),scale(power(lo,m),-1)),Q(1,m))
        # For fixed minimum s the integral in b includes a saturated part.
        int_t = add(lo,scale(add(power(hi,m+1),scale(power(lo,m+1),-1)),Q(1,m+1)))
        root += 3*interval(mul(tail,int_a),i,i+1)
        th += interval(mul(density,int_t),i,i+1)
    assert root == 3*th/m
    print('Continuous K4: r',r,'root moment',root,'threshold moment of order',m,th)
# Direct quadrature of V3 in the logistic coordinate, compared with a zeta series.
def simpson(f,n=40000):
    a,h = -45,90/n
    return h/3*(f(a)+f(45)+fsum((2 if i%2==0 else 4)*f(a+h*i) for i in range(1,n)))
first = 2*simpson(lambda x: log1p(exp(x))/(1+exp(x)))
second = simpson(lambda x: log1p(exp(x))*log1p(exp(-x)))
zeta3 = fsum(1/j**3 for j in range(1,200001))
assert abs(first-pi*pi/3)<1e-11 and abs(second-2*zeta3)<3e-11
print('V3: terms %.12f %.12f, v %.12f' % (first,second,first-second))
