"""Internal checks for PC-677. Python standard library, no downloaded data."""
from fractions import Fraction as F
from math import cosh, exp, fsum, log, sinh, tanh, isclose
from random import Random
import sys
if not __debug__:
    sys.exit("Enable assertions.")

def tr(a):
    return list(map(list, zip(*a)))

def mm(a, b):
    bt = tr(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]

def mv(a, v):
    return tr(mm(a, tr([v])))[0]

def eye(m):
    return [[F(i == j) for j in range(m)] for i in range(m)]

def inverse(a):
    # Also check positive pivots, for symmetric inputs.
    n = len(a)
    w = [u[:] + v for u, v in zip(a, eye(n))]
    for i in range(n):
        d = w[i][i]
        assert d > 0
        w[i] = [x/d for x in w[i]]
        for j in range(n):
            if i != j:
                t = w[j][i]
                w[j] = [x-t*y for x, y in zip(w[j], w[i])]
    assert [row[:n] for row in w] == eye(n)
    return [row[n:] for row in w]

def gram_shift(lags, a):
    # Coordinates in the v basis. Inner product matrix E, not identity.
    n = len(lags)
    e = [[lags[abs(i-j)]/a**abs(i-j) for i in range(n)] for j in range(n)]
    h = mv(inverse(e), [F(1)]*n)
    assert mv(e, h) == [1]*n and h[-1] != 0
    q = tr(eye(n)[1:] + [[(x-y)/h[-1] for x, y in zip(h, [0]+h[:-1])]])
    assert mm(tr(q), mm(e, q)) == e and mv(q, h) == h
    z = eye(n)
    for k in range(n):
        assert a**k * mm(e, z)[0][0] == lags[k]
        if k+1 < n:
            z = mm(q, z)
    # Minus the basis reversal times Q^(n-1) is an odd reflection.
    rev = [[-x for x in row] for row in reversed(z)]
    assert mm(rev,rev) == eye(n)
    assert mm(tr(rev),mm(e,rev)) == e
    assert mm(q,mm(rev,q)) == rev
    assert mv(rev,h) == [-x for x in h]
    assert tr(rev)[0] == [-x for x in eye(n)[0]]
    return sum(h), a**n * mm(e, mm(q,z))[0][0]

C = F(129,64)
def test_gram():
    ntests = 0
    for m in [1,2,3,4,5,7,9,12]:
        for r in [F(1,10), F(1,2), F(4,5)]:
            d, c = F(2), 2*(1-r)/(1+r)
            dm = d+(m-1)*c
            g = [[r**abs(i-j) for i in range(m)] for j in range(m)]
            assert 2*sum(map(sum,inverse(g))) == dm
            for a in (F(7,8), F(99,100), F(999999,1000000)):
                s, after = gram_shift([r**k for k in range(m)],a)
                assert s == 1+(m-1)*(a-r)/(a+r)
                assert after != r**m
                assert d <= 2*s <= dm
                for alpha in (F(0), F(1,3), F(1)):
                    cap = alpha*dm + (1-alpha)*d
                    actual = alpha*2*s + (1-alpha)*d
                    rate = (float(alpha*s)*(-log(a))+float((1-alpha)*c))/float(C)
                    assert actual <= cap
                    assert float(actual)+(m-1)*float(C)*rate >= float(dm)-1e-12
                    if m >= 2:
                        assert (dm-cap)/(m-1) == (1-alpha)*c
                ntests += 1
    for m in [2,3,6,10]:
        # A non-AR mixture with alternating signs.
        h = [(3*F(-3,5)**k+F(1,4)**k)/4 for k in range(m)]
        gram_shift(h, F(19,20))
    print("exact Gram shifts, reversal, KL and cap:",ntests,"AR blocks + 4 non-AR blocks")
    r = F(1,2)
    print("u=1 r=1/2 C=%s full=%s"%(C,2*(1-r)/(1+r)/C))
    for a in [F(99,100), F(9999,10000), F(999999,1000000)]:
        s, later = gram_shift([r**k for k in range(8)],a)
        print("8 visits, exp(-eps)=%s, B=%.8f, rate=%.9f, next covariance=%.7f" %
              (a,2*s,float(s/C)*(-log(a)),float(later)))

def cost():
    for u in [1.0,-0.7]:
        for r in [0.1, 0.5, 0.8, 0.975]:
            lam = -log(r)
            def integrand(t):
                x = lam*(t-0.5)
                g = u*cosh(x)/cosh(lam/2)
                gp = lam*u*sinh(x)/cosh(lam/2)
                return (gp+lam*g)**2/lam
            n = 2048
            s = fsum((1 if j==0 or j==n else 4 if j%2 else 2)*integrand(j/n)
                     for j in range(n+1))/(3*n)
            target = 2*u*u*(1-r)/(1+r)
            assert isclose(s,target,abs_tol=1e-11,rel_tol=1e-11)
            assert lam*u*u > target
    print("8 physical reversal cost integrals within 1e-11; constant-mean controls strictly higher")

def decode(gaps):
    l = 13/32
    return [0.5*log((gaps[j-1]-l)/(gaps[j+1]-l))
            for j in range(1,len(gaps)-1) if 4/64<gaps[j]<5/64]

def clocks():
    rng = Random(677)
    l = 13/32
    vals = [-2.0,-1.2,0.0,1.3,1.0,2.0]
    def G(x):
        return (1+tanh(x))/128
    for rep in range(60):
        gaps = []
        for i,y in enumerate(vals):
            t = 10**6 if i==2 else exp(rng.gauss(-0.5,1))
            inner,outer = 1/16+G(rng.gauss(0,1)),1/8+G(rng.gauss(0,1))
            left,right = l+t*(1+tanh(y))/2,l+t*(1-tanh(y))/2
            assert isclose(left+right,2*l+t,rel_tol=1e-14)
            gaps += [left,inner,right,outer]
        assert max(abs(x-y) for x,y in zip(decode(gaps),vals)) < 2e-11
        for j in range(len(gaps)):
            for k in range(j+1,len(gaps)+1):
                # Only complete gaps. Both physical-window boundary fragments are omitted.
                a = decode(gaps[j:k])
                b = decode(gaps[j:k][::-1])
                expected = [y for h,y in enumerate(vals) if j<=4*h and 4*h+2<k]
                assert len(a)==len(b)==len(expected)
                assert all(abs(x-y)<2e-11 for x,y in zip(a,expected))
                assert all(abs(x+y)<2e-11 for x,y in zip(a,reversed(b)))
    print("18000 cropped lists checked with an unlabelled gap exceeding 100000, both directions")

if __name__=="__main__":
    test_gram()
    cost()
    clocks()
