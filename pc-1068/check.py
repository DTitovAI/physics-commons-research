"""Exact finite checks for the written argument. Python 3, standard library."""
from fractions import Fraction as F
from itertools import product

def moments():
    squared = ((F(1, 2), F(8, 9)), (F(5), F(1, 9)))
    even = [sum(prob * x**k for x, prob in squared) for k in range(4)]
    assert even == [1, 1, 3, F(14)]
    # Symmetric, so odd moments vanish. Sixth differs from N(0,1).
    assert even[3] != 15
    for k in range(1, 5001):
        eps = F(1, 100000*(k+5)**2)
        alpha = (2*k+6)*eps
        assert 2*k*eps < alpha
        assert -F(5,2)+5*eps+2*k*eps+5*alpha+5*(alpha+2*eps) < -2
    assert -F(1,2)+F(1,20) < -F(1,3) < -F(1,20)-2*F(1,10)
    print("letter even moments through 6:", *even)
    print("comparison exponents: k=1..5000 and DBM time inequalities OK")

def block():
    # Exact determinant identity. One active coordinate, two exterior
    # coordinates with opposite signs. Includes roots on both sides and zero.
    trials = violations = 0
    for b, c, l, r, y in product((-2,-3), (2,3), range(1,5), range(1,5),
                                  (F(-1,20), F(0), F(1,20))):
        l, r = F(l,25), F(r,25)
        a = y + l*l/b + r*r/c
        def f(x):
            return a-x-l*l/(b-x)-r*r/(c-x)
        M = 1 + l*l + r*r
        for x in (-F(1,4),F(0),F(1,4),y,y/M):
            det = (a-x)*(b-x)*(c-x)-l*l*(c-x)-r*r*(b-x)
            u = l*l/(b*(b-x))+r*r/(c*(c-x))
            assert det == (b-x)*(c-x)*f(x)
            assert f(x) == y-x*(1+u)
            assert 0 < u <= M-1
            violations += f(x) != y-x*(1-u)
        low, high = sorted([y,y/M])
        assert f(low) >= 0 and f(high) <= 0
        trials += 1
    assert violations > 0
    print("two-sided Schur brackets:", trials, "wrong-sign detections:", violations)

def grid():
    # Exercise the endpoint estimate in the proof of the sharp-window limit.
    # Cells carry several repeated indices, including at both end strips.
    levels = [F(k,5) for k in range(4,121)] + [F(7),F(7),F(9),F(10)]
    def tri(x):
        return max(F(0),1-abs(x))
    def cdf(x):
        if x<=-1: return F(0)
        if x<=0: return (1+x)**2/2
        if x<=1: return 1-(1-x)**2/2
        return F(1)
    pairs = [(x,y,tri(x-y)) for i,x in enumerate(levels)
             for j,y in enumerate(levels) if i!=j and abs(x-y)<1]
    assert sum(1 for x,y,v in pairs if x==y) == 10
    tests = 0
    for a,b in product((F(7),F(39,5),F(9)), (F(10),F(12),F(49,3))):
        sharp = sum(v for x,y,v in pairs if a<=x<b and a<=y<b)
        one = sum(v for x,y,v in pairs if a<=x<b)
        smooth = sum(v*(cdf(b-x)-cdf(a-x)) for x,y,v in pairs)
        boundary = sum(v for x,y,v in pairs if min(abs(x-a),abs(x-b))<=2)
        assert abs(sharp-smooth) <= boundary
        assert sharp < one
        tests += 1
    print("sharp window tests:", tests, "ordered tied pairs retained: 10")

def choice():
    # Nonnegative local costs depend on triples of consecutive groups.
    # Top-heavy values test that a sum of conditional means is minimized.
    mmax = 12
    def loss(m, bits):
        a,b,c = bits
        return F((a+2*b-3*c+m%3)**2,m) + 8*int(a==b==c)
    def E(m, known):
        opts = [[known[i]] if i<len(known) else (0,1) for i in range(m-1,m+2)]
        vals = [loss(m,v) for v in product(*opts)]
        return sum(vals)/len(vals)
    prefix = []
    for k in range(mmax+2):
        local = range(max(1,k-1),k+2)
        values = [sum(E(m,prefix+[v]) for m in local) for v in (0,1)]
        assert sum(values)/2 == sum(E(m,prefix) for m in local)
        prefix.append(int(values[1]<values[0]))
        if k>=2:
            assert E(k-1,prefix) <= sum(E(m,[]) for m in range(1,k+2))
    print("finite-choice prefixes checked:", mmax)


def endpoint():
    # A monotone deformation of squared levels preserves all coincidences.
    levels = [F(k,17) for k in range(68,206)] + [F(5), F(7)]
    def squeeze(x):
        return int(x)+(x-int(x))/8
    assert all(0 <= x-squeeze(x) < 1 for x in levels)
    for a,b in product(levels,levels):
        assert (a<b)==(squeeze(a)<squeeze(b))
        d = abs(squeeze(a)-squeeze(b))
        assert min(abs(d-int(d)),abs(d-1-int(d))) <= F(1,8)
    assert any(F(2,5)<a-b<F(3,5) for a,b in product(levels,levels))
    print("one-eighth squeeze: order, multiplicities and forbidden differences OK")

def scope_test():
    # The support is disjoint from every 1/4-neighborhood of an integer.
    h = F(1,16)
    a, b = F(1,2)-h, F(1,2)+h
    assert a > F(1,4) and b < F(3,4)
    # 3 < pi < 22/7 and pi^2 < 10.
    assert F(22,7)**2 < 10 and F(22,7)*b < 2
    upper = b - b**3/2 + b**5/6
    assert upper < F(1,2)
    lower = (1-1/(3*a)**2)*h
    assert lower == F(185,7056) > 0
    print("section 10: integral of S upper bound", upper, "GOE tent integral exceeds", lower)

if __name__=="__main__":
    assert __debug__
    moments()
    block()
    grid()
    choice()
    endpoint()
    scope_test()
