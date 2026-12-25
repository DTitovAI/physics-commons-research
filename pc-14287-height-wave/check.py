"""Independent finite checks of formulas (8), (12), (13), (15). Standard library."""
import cmath
from fractions import Fraction as F
from functools import lru_cache
import math
import random

def all_cuts(w, n):
    total = 0
    for mask in range(1 << (n-1)):
        head, val = 0, 1
        for i in range(1,n+1):
            val *= w[head,i]
            if mask & (1 << (i-1)):
                val *= -1
                head = i
        total += val
    return (-1)**(n+1) * total

def covering(w, n):
    @lru_cache(None)
    def rec(s,t):
        if not t:
            return math.prod(w[0,j] for j in range(1,s+1))
        ans = 0
        for i in range(t+1,s+1):
            later = math.prod(w[t,j] for j in range(i+1,s+1))
            for a in range(t):
                ans += (w[a,i]-w[a+1,i])*later*rec(i-1,a)
        return ans
    return (-1)**(n+1)*rec(n,n-1)

def triangular_inverse(w,n):
    # Solve the upper triangular inverse column by back substitution.
    sol = {n:1}
    for a in reversed(range(n)):
        sol[a] = -sum((-1)**(i-a)*math.prod(w[a,j] for j in range(a+1,i+1))*sol[i]
                      for i in range(a+1,n+1))
    return sol[0]

def cases():
    rng = random.Random(14287)
    count = 0
    for n in range(1,13):
        for trial in range(20):
            w = {(a,i):rng.randrange(0,9) for i in range(1,n+1) for a in range(i)}
            if trial == 0:
                w = {(a,i):i for a,i in w}
                if n>1:
                    assert all_cuts(w,n)==0
            ans = all_cuts(w,n)
            assert ans == covering(w,n) == triangular_inverse(w,n)
            count += 1
    print("exact integer comparisons of three inverse formulas:",count)

def finite_partition():
    # On a line, compare an independent inverse formula with the covariance from all
    # admissible subsets. This auxiliary calculation uses discrete site
    # conditioning and only probes the inverse derivative convention
    # at the level of a partition-sum test.
    z = [F(1,2),F(7,3),F(1,7),F(5,4),F(3,10),F(17,13)]
    n = len(z)
    sets = [(tuple(i for i in range(n) if (mask>>i)&1)) for mask in range(1<<n)
            if not mask & (mask<<1)]
    weights = {s:math.prod((z[i] for i in s),start=F(1)) for s in sets}
    total = sum(weights.values())
    def p(*sites):
        return sum(w for s,w in weights.items() if all(i in s for i in sites))/total
    m = [p(i) for i in range(n)]
    # On a chain, separate the two sides given an empty site.
    for i in range(n):
        ns = [k for k in (i-1,i+1) if 0 <= k < n]
        assert z[i] == m[i]*(1-m[i])**(len(ns)-1)/math.prod(1-m[i]-m[k] for k in ns)
        for j in range(n):
            c = lambda u: p(u,j)-m[u]*m[j]
            diff = c(i)/m[i]-(len(ns)-1)*c(i)/(1-m[i])
            diff += sum((c(i)+c(k))/(1-m[i]-m[k]) for k in ns)
            assert diff == int(i==j)
    print("auxiliary six-site inverse response against exact covariances: 36 entries")

def beta(w):
    return 2/((1-1j*w)*(2-1j*w))

def multiplier(R,w):
    # Integrate (2) after translating by R and factoring out exp(2R).
    def term(a):
        v = complex(-a,w)
        return (cmath.exp(2*R*v)-1)/v if v else 2*R
    def integ(v):
        return (1+math.exp(-2*R))*v(1)-v(2)-math.exp(-2*R)*v(0)
    mass = .5*(1-math.exp(-4*R))-2*R*math.exp(-2*R)
    return cmath.exp(-1j*w*R)*integ(term)/mass

def phase():
    w0 = .3
    a0 = 1/abs(beta(w0))
    lo,hi = a0-.015,a0+.015
    assert 1 < lo < hi < 1.5 and 1/hi > abs(beta(2*w0))
    for R in (5000,5000.75,5100.1):
        Z = 32
        # Use a log bound if floating point underflows.
        logtheta_upper = math.log(8*R)-R
        assert math.log(8*Z)+logtheta_upper/6 < -60
        angle = cmath.phase(beta(w0))-math.pi
        k = round((R*w0-angle)/(2*math.pi))
        assert abs(multiplier(R,0)-1)<1e-13
        for j in range(-40,41):
            phi = j*.001
            w = (angle-phi+2*math.pi*k)/R
            q = multiplier(R,w)
            assert (1/lo+q).real>0>(1/hi+q).real
            if abs(j)==40:
                assert q.imag*j < 0
            for n in range(2,30):
                assert abs(multiplier(R,n*w))<1/hi
    print("linear first-mode rectangle and higher modes: 3 radii, 81 phases each")
    print("Checks are finite diagnostics only. They do not certify a radius of coexistence.")

if __name__=="__main__":
    cases()
    finite_partition()
    phase()
