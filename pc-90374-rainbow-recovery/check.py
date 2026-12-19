"""Independent finite tests for the transport and optical reductions."""
from collections import Counter
from fractions import Fraction as Q
from math import pi, sqrt, sin, cos, acos

def atoms(pairs):
    r = Counter()
    for x, s in pairs:
        r[x % 1] += s
    return r

def add(A, B, sign=1):
    return atoms(list(A.items())+[(x, sign*s) for x, s in B.items()])

def shift(A, a):
    return atoms([(x+a, s) for x, s in A.items()])

def diff(A, a):
    return add(A, shift(A, a), -1)

def norm(A):
    # On each arc the transport flux is a fixed cumulative count plus
    # one common circulation. Minimize its L1 norm at a weighted median.
    assert sum(A.values()) == 0
    pos = sorted(set(A) | {Q(0), Q(1)})
    weights = Counter()
    c = 0
    for x, y in zip(pos, pos[1:]):
        c += A[x]
        weights[c] += y-x
    assert sum(weights.values()) == 1
    return min(sum(abs(h-k)*v for h, v in weights.items()) for k in weights)

def measure(M, a, e):
    Y = lambda p: p*a+e(p)
    mu = atoms([(Y(p), 1) for p in range(-M, M+1) if abs(p) >= 2])
    E = atoms([(Y(-M), 1), (Y(M)+a, -1)])
    core = atoms([(Y(2), 1), (Y(-2)+a, -1)])
    for p in list(range(-M+1, -1))+list(range(3, M+1)):
        core = add(core, atoms([(Y(p), 1), (Y(p-1)+a, -1)]))
    assert norm(add(diff(mu, a), add(E, core), -1)) == 0
    assert norm(add(diff(mu, a), core, -1)) > 0
    return mu, core

a = Q(23, 100)
b = Q(231, 1000)
c = Q(7, 50)
e = lambda p: -c/p
f = lambda p: -c/p+Q(1, 100*p**3)
for M in (8, 25, 63, 127):
    X, L = measure(M, a, e)
    Y, _ = measure(M, a, f)
    U, LL = measure(2*M, a, e)
    V, _ = measure(2*M, a, f)
    assert norm(diff(add(LL, L, -1), b)) <= 4*c/M
    tail = add(add(U, V, -1), add(X, Y, -1), -1)
    assert norm(diff(diff(tail, a), a)) <= Q(4, 100*M*M)
    assert norm(add(diff(diff(X, a), b), diff(diff(X, b), a), -1)) == 0
print("16 exact endpoint identities, all 16 missing-endpoint faults detected")
print("4 cutoffs: first-order and third-order tail estimates and commutation pass")

# Grid test for the last residue-count step. No floating arithmetic.
assert [(L, D) for L in [1, 2] for D in range(1, 10)
        if Q(9,10) < Q(L,D) < Q(11,10)] == [(1,1), (2,2)]
for L in range(3, 41):
    assert sum(k % L in (0,1) for k in range(4000,8001)) < 4000*Q(4,5)
print("Residue test: 3 through 40 rejected, only equal small numerator/denominator survive")

# For g(s)=d*(s-A) the integral in the turn law is elementary.
# Check the asymptotics by actual stationary minimization.
A = 16/9
for d in (-0.001, 0, 0.001):
    def turn(t):
        x = cos(t)
        return acos(x/sqrt(A))+2*d*x*sqrt(A-x*x)
    def grad(t):
        x = cos(t)
        return sin(t)*(1+2*d*(2*x*x-A))/sqrt(A-x*x)
    def correction(p):
        lo, hi = 0, pi/4
        for _ in range(60):
            t = (lo+hi)/2
            if grad(t) < 1/p:
                lo = t
            else:
                hi = t
        return (p*(turn(t)-turn(0))-t)/pi
    B = (1+2*d*(2-A))/sqrt(A-1)
    assert 0.22 < turn(0)/pi < 0.24
    expected = 1/(2*pi*B)
    err = [abs(-p*correction(p)-expected) for p in [16,32,64,128]]
    assert all(3.8 < x/y < 4.2 for x,y in zip(err,err[1:]))
    assert err[-1] < 0.00001
    assert abs(-128*correction(128)-2*pi*expected) > 0.5
print("3 allowed profiles, including both derivative endpoints: leading term passes")
print("All 3 missing-turn-normalization defects detected")
