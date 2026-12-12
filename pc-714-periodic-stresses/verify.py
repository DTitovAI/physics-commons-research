"""Exact rational checks for the statistical matching and the cyclic-flow example.
Run python3 -I -B verify.py. No solver, fitting or floating-point decisions.
"""
from fractions import Fraction as F
from math import isqrt, lcm
from collections import defaultdict


def lagrange(xs, x):
    ans = []
    for i, a in enumerate(xs):
        b = F(1)
        for j, z in enumerate(xs):
            if i != j:
                b *= (x-z)/(a-z)
        ans.append(b)
    return ans


def interpolation():
    count = 0
    for n in range(1, 13):
        s = [F(i, (n+1)*17) for i in range(n+1)]
        r = [F(j * 10**60, n+1) for j in range(n+1)]
        l = lagrange(s, 1)
        m, m0 = lagrange(r, 1), lagrange(r, 0)
        coeff = [(x, y, l[i]*(m[j]-m0[j]))
                 for i, x in enumerate(s) for j, y in enumerate(r)]
        assert sum(c for _, _, c in coeff) == 0
        assert sum(abs(c) for _, _, c in coeff) < F(1, 10**15)
        for a in range(n+1):
            for b in range(n+1):
                assert sum(c*x**a*y**b for x, y, c in coeff) == int(b != 0)
                count += 1
    print("Tensor interpolation, degrees 1..12: %d exact monomial tests." % count)


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]


def plus(p, q):
    return (p[0]+q[0], p[1]+q[1], p[2]+q[2])


def common(a):
    den = lcm(*(v.denominator for u in a.values() for v in u))
    return den, {p: tuple(int(v*den) for v in u) for p,u in a.items()}


def check(a):
    for k,b in a.items():
        assert dot(k,k) and dot(k,b) == 0
        assert a[tuple(-x for x in k)] == tuple(-x for x in b)


def rhs(pairs, divisor=1):
    # Each actual Fourier coefficient is i times the stored real vector.
    # Integer accumulation before projection and common division.
    den = lcm(*(a[0]*b[0] for a,b in pairs))
    sums = defaultdict(lambda:[0,0,0])
    for (da,a),(db,b) in pairs:
        scale = den//(da*db)
        for p,u in a.items():
            for q,v in b.items():
                c = dot(p,v)*scale  # (p+q).v = p.v
                if c:
                    w = sums[plus(p,q)]
                    w[0] += c*u[0]
                    w[1] += c*u[1]
                    w[2] += c*u[2]
    result = {}
    for k,v in sums.items():
        m = dot(k,k)
        assert m
        n = dot(k,v)
        w = tuple(F(x*m-n*y,m*den*divisor) for x,y in zip(v,k))
        if any(w):
            result[k] = w
    check(result)
    return result


def sqrt_hi(x):
    assert x >= 0
    d = 10**15
    y = F(isqrt(x.numerator*d*d//x.denominator)+1, d)
    assert y*y >= x
    return y


def exp_hi(x):
    assert 0 <= x < 30
    p = s = F(1)
    for i in range(1, 31):
        p *= x/i
        s += p
    return s + p*x/31/(1-x/32)


def dec(x, upper=False, digits=12):
    d = 10**digits
    n = -((-x*d)//1) if upper else (x*d)//1
    return ("-" if n<0 else "") + str(abs(n)//d)+"."+str(abs(n)%d).zfill(digits)


def example(q=7, T=F(1,4)):
    nu = F(1,10**6)
    a = {}
    for j in range(3):
        p = tuple(int(i==(j+2)%3) for i in range(3))
        for sign in [-1,1]:
            a[tuple(sign*i for i in p)] = tuple(F(-sign*int(i==j),2) for i in range(3))
    check(a)
    bs, tables = [a], [common(a)]
    for j in range(q):
        bj = rhs([(tables[i],tables[j-i]) for i in range(j+1)], j+1)
        assert all(sum(k)%2==(j+2)%2 for k in bj)
        bs.append(bj)
        tables.append(common(bj))
    assert sum(dot(x,x) for x in a.values())==F(3,2)
    assert sum(dot(x,x) for x in bs[1].values())==F(3,4)
    # Check b_1 independently using -sin(y)cos(z) and its cyclic shifts.
    assert len(bs[1]) == 12
    for k,w in bs[1].items():
        j = k.index(0)
        assert w[j] == F(k[(j+1)%3],4) and dot(w,w) == F(1,16)
    grad = visc = residual = F(0)
    state = defaultdict(lambda:[F(0),F(0),F(0)])
    for j,bj in enumerate(bs):
        weight = T**(j+1)/(j+1)
        grad += weight*sum(sqrt_hi(dot(k,k)*dot(v,v)) for k,v in bj.items())
        visc += weight*nu*sqrt_hi(sum(dot(k,k)**2*dot(v,v) for k,v in bj.items()))
        for k,v in bj.items():
            for i in range(3):
                state[k][i] += T**j*v[i]
    for j in range(q,2*q+1):
        n = rhs([(tables[i],tables[j-i]) for i in range(j-q,q+1)])
        residual += T**(j+1)/(j+1)*sqrt_hi(sum(dot(v,v) for v in n.values()))
    err = exp_hi(grad)*(residual+visc)
    low = sum(dot(v,v) for k,v in state.items() if dot(k,k)==1)/2
    # Odd-parity modes make the half-difference of the two translates.
    half = {k:tuple(v) for k,v in state.items() if sum(k)%2}
    check(half)
    wt = common(half)
    nr = rhs([(wt,wt)])
    # C = -b1 in physical variables. -int R:grad C = -<C,N(half)>.
    force = sum(dot(w,nr.get(k,(0,0,0))) for k,w in bs[1].items())
    fmargin = F(7,4)*(F(5,2)+err)*err
    transfer = F(3,4)-low
    margin = (F(5,4)+err/2)*err
    lower, upper = transfer-margin-F(3,2)*nu*T, transfer+margin
    print("Cyclic Euler polynomial degree",q,"T =",T,"modes per coefficient",[len(b) for b in bs])
    print("Integral gradient upper",dec(grad,True),"viscous residual upper",dec(visc,True))
    print("Integral polynomial residual upper",dec(residual,True),"L2 error upper",dec(err,True))
    print("Integrated outward transfer",dec(lower),dec(upper,True))
    print("Initial-energy fraction",dec(4*lower/3),dec(4*upper/3,True))
    print("Reynolds pairing at T",dec(force-fmargin),dec(force+fmargin,True))
    assert F(2292841385,10**11)<transfer<F(2292841387,10**11)
    assert F(7215147173,10**10)<force<F(7215147174,10**10)
    print("Polynomial 3/4 minus first-shell energy",dec(transfer),dec(transfer,True))
    print("Polynomial stress pairing",dec(force),dec(force,True))
    assert grad<F(899207,10**6) and visc<F(3676,10**10)
    assert residual<F(7821,10**10) and err<F(2826,10**9)
    assert F(229245,10**7)<lower and upper<F(229320,10**7)
    assert F(305660,10**7)<4*lower/3 and 4*upper/3<F(305760,10**7)
    assert F(721502,10**6)<force-fmargin and force+fmargin<F(721528,10**6)
    print("All strict rational endpoints in example.md verified.")


if __name__=="__main__":
    interpolation()
    example()
