"""Finite controls for the E9 paper. Python 3 standard library, no input data."""
from fractions import Fraction as F
from itertools import product
from math import (acosh, ceil, comb, cos, exp, log, pi, sin, sinh, sqrt)
import cmath

assert __debug__


def variation(a, b):
    return sum(abs(x-y) for x, y in zip(a, b))


def obstruction(k):
    # Only the second coordinate can go missing.
    t = F(1, k)
    full = [t]*k
    mm = [[t*int(i!=j) for j in range(k)] for i in range(k)]
    assert all(max(row)==t and min(row)==0 for row in zip(*mm))
    assert max(variation(mm[0], row) for row in mm)==2*t
    assert all(variation(row, [0]*k)==1-t for row in mm)
    assert all(sum(row)+sum(full)==2-t for row in mm)
    # Keeping only the first coordinate everywhere realizes the lower bound.
    assert sum(min(x, y) for x, y in zip(full, mm[-1]))==1-t
    assert (2*t)**2 <= 16*2*(1-t)
    scale = [1-t,1+t]
    assert scale[1]**2-scale[0]**2==4*t
    assert all((s-1)**2==t*t for s in scale)
    # Alternating supports, with two spectral directions available.
    assert sum((x-F(1,2))**2 for x in (0,1))==F(1,2)


def rank_one():
    # Arbitrarily oriented rank-one factors with noncommuting label matrices.
    for u, v in [((1,0),(1j,1)), ((1,1j),(1j,1)), ((3+2j,1),(2,-1j)),
                 ((1,-2j),(3j,1-1j)), ((0,0),(1,-1))]:
        def gram(a):
            return [[x.conjugate()*y for y in a] for x in a]
        a, b = gram(u), gram(v)
        tr_ab = sum(a[i][j]*b[j][i] for i,j in product(range(2), repeat=2))
        z = sum(x.conjugate()*y for x,y in zip(u,v))
        assert abs(tr_ab-abs(z)**2)<1e-11
        phase = z.conjugate()/abs(z) if z else 1
        cost = sum(abs(x-phase*y)**2 for x,y in zip(u,v))
        assert abs(cost-(sum(abs(x)**2 for x in u+v)-2*sqrt(tr_ab.real)))<1e-11
        # Eigenvalues of the 2 x 2 Gram difference give trace variation.
        c, d, off = (a[0][0]-b[0][0]).real, (a[1][1]-b[1][1]).real, a[0][1]-b[0][1]
        disc = sqrt((c-d)**2+4*abs(off)**2)
        assert cost <= (abs(c+d+disc)+abs(c+d-disc))/2+1e-10


def mul(p, q):
    r = [F(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            r[i+j]+=a*b
    return r


def value(p, x):
    return sum(c*x**i for i,c in enumerate(p))


def period():
    # Compare exact blank and marked power sums to direct vacuum pairings.
    raw = [F(5,7),F(2,3),F(1,2),F(1,2),F(1,3),F(0)]
    lam = max(raw)
    gap = 1-raw[1]/lam
    B = 2
    eps = 1e-8
    d = ceil((B+log(4/(float(gap)*eps)))/(4*sqrt(float(gap))))
    assert sum(raw)/lam<exp(B)
    # Construct the comparison Chebyshev polynomial in the raw coordinate.
    x = [F(-1), 2/(lam*(1-gap))]
    p, q = [F(1)], x
    for _ in range(1, d):
        r = mul(x, q)
        for i in range(len(r)):
            r[i]=2*r[i]-(p[i] if i<len(p) else F(0))
        p,q=q,r
    w = [0]+mul(q,q)
    blank = lambda j: sum(s**j for s in raw)
    ray = lambda j: sum(c*blank(i+j) for i,c in enumerate(w) if c)
    assert ray(0)==sum(value(w,s) for s in raw)>0
    assert 0<=1-ray(1)/(lam*ray(0))<=gap*eps
    assert 1-ray(1)/ray(0)>gap*eps  # negative control without top normalization
    # On these finite data a polynomial annihilating all positive lower
    # levels fits in the budget and exactly attains the top quotient.
    p = [F(1)]
    for s in sorted(set(raw)-{lam,F(0)}):
        p=mul(p,[-s,1])
    assert len(p)-1<=d
    w=[0]+mul(p,p)
    assert ray(1)/ray(0)==lam
    m0=ray(0)
    def reading(f):
        return sum(c*sum(s**j*f(i) for i,s in enumerate(raw))
                   for j,c in enumerate(w) if c)/m0
    a=[[F((3*i-5*j+1)%7-3,5) for j in range(6)] for i in range(6)]
    b=[[F((2*i+4*j+3)%11-5,6) for j in range(6)] for i in range(6)]
    width=2
    for lag in (0,1,3,4,8):
        first = reading(lambda i: a[i][i])/lam**width
        second = reading(lambda i: b[i][i])/lam**width
        pair = reading(lambda i: sum(a[j][i]*s**lag*b[j][i]
                                      for j,s in enumerate(raw)))
        got = pair/lam**(2*width+lag)-first*second
        wanted = sum(a[j][0]*(raw[j]/lam)**lag*b[j][0]
                     for j in range(1,6))/lam**(2*width)
        assert got==wanted
    return d


def windows():
    for n in (20,40,80):
        lo=n//4
        hi=3*n//4
        p=[0]*(n+1)
        for i in range(lo+1,hi):
            for j in range(n-i+1):
                p[i+j]+=comb(n,i)*comb(n-i,j)*(-1)**j
        assert p[0]==0
        for y in (F(0), F(1,10**6), F(1,8), F(1,2), F(3,4), F(1)):
            exact=sum(comb(n,i)*y**i*(1-y)**(n-i) for i in range(lo+1,hi))
            assert value(p,y)==exact
            if y<=F(1,8):
                assert float(exact)<=2*n*float(y)*exp(-n/128)
            if y==F(1,2):
                assert 1-exact<=2*exp(-n/8)
    # The upper window must subtract exactly one top direction.
    assert sum(1-(1-y)**18 for y in (F(1),F(1),F(0)))-1==1


def face():
    cases=0
    for M in (8,13,64,81):
        for spatial, numerator in [(0.03,0.01),(0.5,0.5),(2,1),(10,7)]:
            w=acosh(1+spatial/2)
            for t in range(1,M):
                direct=sum(cmath.exp(2j*pi*t*j/M)*numerator/
                           (spatial+4*sin(pi*j/M)**2) for j in range(M))/M
                rhs=numerator*(exp(-t*w)+exp(-(M-t)*w))/(2*sinh(w)*(1-exp(-M*w)))
                assert abs(direct-rhs)<2e-13
                cases+=1
    # Complex centering via the four phases.
    a, b = [2+3j,4j,1], [1,1j,-3+1j]
    x = [1,.75,.5]
    for t in (0,1,5):
        def quad(z):
            return sum(abs(u+z*v)**2*w**t for u,v,w in zip(a,b,x))-abs(a[0]+z*b[0])**2
        got=sum(z.conjugate()*quad(z) for z in (1,-1,1j,-1j))/4
        target=sum(a[i].conjugate()*b[i]*x[i]**t for i in (1,2))
        assert abs(got-target)<1e-11
    return cases


def stars():
    # Four real quaternion coordinates. A discrete symmetric law on the
    # signed axes has the same first and second moments as uniform S^3.
    # Count walks by displacement rather than enumerating 8**6 paths.
    paths={(0,0,0,0):1}
    for _ in range(6):
        nxt={}
        for x,c in paths.items():
            for i,z in product(range(4),(-1,1)):
                y=list(x)
                y[i]+=z
                key=tuple(y)
                nxt[key]=nxt.get(key,0)+c
        paths=nxt
    for j,v in [(1,6),(2,51)]:
        assert sum(c*sum(t*t for t in x)**j for x,c in paths.items())==v*8**6
    assert F(216,51)>4
    assert 1.5-sqrt(216/51)/4<1


if __name__=='__main__':
    for k in [2,3,8,32,64,128]:
        obstruction(k)
    rank_one()
    assert exp(-100)<1e-40  # N=10000, n=100, t=0.01 for the escaping atom
    print("PASS rotating rank defect, varying support, diffuse costs and zero-time control")
    print("PASS complex singular Gram factors and trace variation")
    print("PASS exact trace quotient and marked powers, comparison degree",period())
    windows()
    print("PASS binomial windows and vacuum subtraction")
    print("PASS temporal Fourier identities",face(),"and mixed polarization")
    stars()
    print("PASS star second and fourth moments and exponent")
    print("Finite examples only. No continuum certification.")
