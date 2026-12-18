"""Exact tests for one column, ignoring only irrelevant free leaf factors."""
from fractions import Fraction as F
from itertools import product
from math import prod, factorial

signs = (-1, 1)


def column(e, perturb=0):
    # Vertices 0,1 are the plane endpoints, 2,3 are the terminals.
    x = [F(1, 2), F(8, 15), F(4, 7), -F(3, 5)]
    y = [F(1, 4), F(2, 7), F(3, 10), e*F(1, 3)]
    p, z = -prod(x), prod(y)
    d = (p-z)/(1-p*z)
    r = F(2, 3)
    direct = [r, d/r + perturb]
    assert all(abs(t)<1 for t in direct+x+y)
    # tanh of both terminal strengths, between tanh(Delta/8) and tanh(Delta/4).
    terminal = F(1,14*10**6)
    edges = [(0, 2, terminal), (3, 1, terminal)]
    for route, ts in [([2, 4, 3],direct), ([2, 5, 6, 7, 3],x),
                      ([2, 8, 9, 10, 3],y)]:
        edges.extend(zip(route, route[1:], ts))
    # Omit common cosh factors. Use a common denominator for speed.
    den = prod(t.denominator for _, _, t in edges)
    weights = {}
    for ab in product(signs, repeat=2):
        total = 0
        for other in product(signs, repeat=9):
            s = ab + other
            total += prod(t.denominator+t.numerator*s[i]*s[j] for i,j,t in edges)
        weights[ab] = F(total,den)
    for (a,b),total in weights.items():
        k = prod(direct)
        target = 2**9*(1-p*z+k*(z-p) + a*b*terminal**2*(k*(1-p*z)+z-p))
        assert total == target
    return weights


def tilt(w, z):
    t = {a:w[a]*z[a] for a in w}
    return {a:t[a]/sum(t.values()) for a in w}


def test():
    assert sum(F(4**n, factorial(n)) for n in range(9))>50
    h = F(3,50)
    upper = F(4,3)*h**4*(4-3*h)/(1-h)**2
    assert upper < F(1,2)
    # The gap K-atanh(tanh K*tanh 9) increases with K.
    # At K=2, exp(2*Delta) = (1+exp(-14))/(1+exp(-22)).
    lo = sum(F(1,factorial(k)) for k in range(21))
    hi = lo + F(2,factorial(21))
    e2min = (1+hi**(-14))/(1+lo**(-22))
    e2max = (1+lo**(-14))/(1+hi**(-22))
    t = F(1,14*10**6)
    assert ((1+t)/(1-t))**4 < e2min < e2max < ((1+t)/(1-t))**8
    print("Terminal field lies in the specified interval")
    print("Peierls upper bound using exp(4)>50 =",upper)
    a, b = column(-1), column(1)
    assert len(set(a.values())) == len(set(b.values())) == 1
    assert a != b
    for e, old in [(-1,a),(1,b)]:
        new = column(e,F(1,100))
        assert new[(1,1)] > new[(1,-1)]
        prior = {k:F(1,4) for k in old}
        likelihood = {k:new[k]/old[k] for k in old}
        changed = tilt(prior, likelihood)
        assert changed != prior
        assert tilt(changed,{k:1/v for k,v in likelihood.items()}) == prior
        assert tilt(prior,{k:b[k]/a[k] for k in a}) == prior
        print("epsilon", e, "equal weights", old[(1,1)],
              "broken gap",new[(1,1)]-new[(1,-1)],"tilt and inverse OK")
    print("4 columns x 4 endpoint choices x 512 internal configurations OK")


if __name__ == '__main__':
    test()
