"""Certificate for the fixed-energy cyclic shell. Python 3.9+, exact arithmetic.
Run with assertions on. No packages, network or floating-point tests.
Fourier recursion adapted from the author's PC-714 issue 640, now with
monomial indices, first viscosity derivatives and a complex-domain bound.
"""
from fractions import Fraction as F
from collections import defaultdict
from math import lcm, isqrt, comb, factorial, prod
import sys

K, T, V = 14, F(1,4), F(1,10**6)
MU = T*V
SCALE = 10**19


def up(x):
    assert x >= 0
    return F(-((-x*SCALE)//1), SCALE)


def root(x):
    x = F(x)
    assert x >= 0
    if not x:
        return F(0)
    y = F(isqrt(x.numerator*SCALE**2//x.denominator)+1, SCALE)
    assert x <= y*y
    return y


def dec(x, upper=True, digits=12):
    d = 10**digits
    n = -((-x*d)//1) if upper else (x*d)//1
    return ("-" if n < 0 else "")+str(abs(n)//d)+"."+str(abs(n)%d).zfill(digits)


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def common(a):
    den = lcm(*(v.denominator for row in a.values() for v in row))
    return den, {p: tuple(int(v*den) for v in row) for p,row in a.items()}


def start():
    v = {}
    for j in range(3):
        for s in [-1, 1]:
            k = tuple(s*int(i == (j+2)%3) for i in range(3))
            d = tuple(int(i == j) for i in range(3))
            v[k+d] = tuple(-F(s,2)*x for x in d)
    return v


def coeff(pairs, divisor):
    # first index triple is k, second is the amplitude multi-index.
    den = lcm(*(a[0]*b[0] for a,b in pairs))
    S = defaultdict(lambda: [0,0,0])
    for (d,a),(e,b) in pairs:
        h = den//(d*e)
        for p,u in a.items():
            for q,v in b.items():
                c = dot(p,v)*h
                if c:
                    w = S[(p[0]+q[0],p[1]+q[1],p[2]+q[2],p[3]+q[3],p[4]+q[4],p[5]+q[5])]
                    w[0] += u[0]*c
                    w[1] += u[1]*c
                    w[2] += u[2]*c
    dst = {}
    for k,u in S.items():
        r = dot(k,k)
        if not r:
            assert not any(u)
            continue
        m = dot(k,u)
        v = tuple(F(u[i]*r-k[i]*m,divisor*den*r) for i in range(3))
        if any(v):
            dst[k] = v
    return dst


def check(a, n):
    for k,u in a.items():
        assert sum(k[3:]) == n and 0 < sum(map(abs,k[:3])) <= n
        assert dot(k,u) == 0
        assert all((k[i]-k[3+(i+1)%3])%2 == 0 for i in range(3))
        assert a[tuple(-x for x in k[:3])+k[3:]] == tuple(-x for x in u)


def levels():
    p = start()
    d = {k:tuple(-x for x in v) for k,v in p.items()}
    P, D = [None,common(p)], [None,common(d)]
    yield p,d
    for n in range(2,K+1):
        p = coeff([(P[i],P[n-i]) for i in range(1,n)],n-1)
        d = coeff([(U[i],W[n-i]) for U,W in [(P,D),(D,P)] for i in range(1,n)],n)
        for k,v in p.items():
            d[k] = tuple(x-F(dot(k,k),n)*y for x,y in zip(d.get(k,(0,0,0)),v))
        d = {k:v for k,v in d.items() if any(v)}
        if n == 2:
            assert d == {k:tuple(-2*x for x in v) for k,v in p.items()}
        P.append(common(p))
        D.append(common(d))
        check(p,n)
        check(d,n)
        yield p,d


def mass(dic,n):
    # At sum |r_i|^2 <= 1. The time factor is already included.
    return sum(root(T**(2*n-2)*dot(v,v)*prod(F(i,n)**i for i in k[3:]))
               for k,v in dic.items())


def shellpoly(shell):
    # Inviscid transfer polynomial at time T from first-shell energy.
    H = defaultdict(F)
    for k,u in shell.items():
        for l,v in shell.items():
            if k[:3] != l[:3]:
                continue
            assert all((a+b)%2 == 0 for a,b in zip(k[3:],l[3:]))
            h = tuple((a+b)//2 for a,b in zip(k[3:],l[3:]))
            n = sum(h)
            if n > 1:
                H[h] -= dot(u,v)*T**(2*n-2)/2
    assert {k:v for k,v in H.items() if sum(k)==2} == {
        k:F(1,128) for k in [(1,1,0),(1,0,1),(0,1,1)]}
    assert all(H.get(k[1:]+k[:1]) == v for k,v in H.items())
    # Reproduce the separate undamped shear formula through degree six.
    boundary = {k:v for k,v in H.items() if k[2]==0 and sum(k)<=6 and v}
    assert boundary=={(m,1,0):(-1)**(m+1)*F(comb(2*m,m),4*64**m*factorial(m)**2)
                      for m in range(1,6)}
    print("Independent shear expansion matches all retained boundary terms.")
    return H


def collect():
    p0, d0 = [0], [0]
    shell = {}
    for n,(p,d) in enumerate(levels(),1):
        p0.append(mass(p,n))
        d0.append(mass(d,n))
        shell.update((k,v) for k,v in p.items() if dot(k,k) == 1)
        print("degree",n,"P,D terms",len(p),len(d),flush=True)
    return p0,d0,shellpoly(shell)


def domain(p0,d0,H,M,X):
    # Bounds on the time-scaled coefficients of degrees 1 to K.
    P,D = [[F(0)]+[up(row[n]*root(M**n)) for n in range(1,K+1)]
           for row in (p0,d0)]
    P[1] = D[1] = root(3*M)
    P[2] = M*T
    D[2] = 2*M*T
    A = [up(p+MU*d) for p,d in zip(P,D)]
    B = A.copy()
    B[1] = up(root(M)*(1+MU))
    B[2] = A[2]/2
    err = [F(0)]
    for n in range(1,K+1):
        visc = MU**2*(n*n*D[n]+sum(i*D[i]*D[n-i] for i in range(1,n))*T)/(n+1)
        # N(P_i,D_j) terms are already included in D_n.
        lin = sum(i*(err[i]*B[n-i]+(A[i]+err[i])*err[n-i]) for i in range(1,n))
        err.append(up(visc+T*lin/max(1,n-1)))
    U = [a+r for a,r in zip(A,err)]
    W = [b+r for b,r in zip(B,err)]
    S = T*sum(F(i,i+j-1)*U[i]*W[j] for i in range(1,K+1)
              for j in range(1,K+1) if i+j > K)
    L = T*(sum(W)+sum(F(i,i+K)*U[i] for i in range(1,K+1)))
    threshold = S+L*X+T*X*X
    print("M",M,"finite error",dec(sum(err)),"S",dec(S),"L",dec(L),
          "bootstrap",dec(threshold),"<",dec(X))
    assert threshold < X and sum(U)+X < 6
    # Difference between actual and inviscid low-shell energy loss.
    y = sum(P[3::2])
    a = root(M/2)
    z = X+sum(err[3::2])+MU*sum(D[3::2])
    first = a*MU*y+(a+y+z/2)*z
    integ = 2*MU*(a+(y+z)/2)*(y+z)/3
    # Drop the terms with total x degree greater than six.
    tail = sum(abs(v)*prod((M*e/sum(k))**e for e in k)
               for k,v in H.items() if sum(k)>6)
    E = first+integ+tail
    print("y",dec(y),"z",dec(z),"omitted polynomial",dec(tail),
          "error",dec(E))
    return E


def curvature(H):
    R = max(sum(abs(v)*k[i]*(sum(k)-1)*3**(sum(k)-2) for k,v in H.items()
                if 3 <= sum(k) <= 6) for i in range(3))
    print("Higher polynomial Hessian",dec(R))
    assert R < F(35,10000)


C0, D0 = F(7675965,10**9), F(1174,10**9)
EC, ED = F(2,10**8), F(1,10**8)
LOWER, UPPER = F(11688296,10**11), F(11688359,10**11)


def edge():
    def coef(m):
        return F(comb(2*m,m),4*64**m*factorial(m)**2)
    def f(a,m,j):
        return (3-a)*a**m if not j else a**(m-1)*(3*m-(m+1)*a)
    # Tail for the value, first derivative, third derivative.
    R=F(1,10**17)
    major=lambda m:coef(m)*3**(m+1)*(m+1)**3
    assert 2*major(10)<R
    third=sum(coef(m)*3**(m-2)*(m*(m-1)*(m-2)+(m+1)*m*(m-1)) for m in range(3,10))
    g3lo=6*coef(2)*(1-10*MU)-third-R
    g3hi=6*coef(2)+third+R
    assert F(5,10000) < g3lo < g3hi < F(6,10000)
    assert sum(major(m) for m in range(1,10))+R < 1
    for j in (1,2):
        assert sum(coef(m)*3**(m+1-j)*(m**j+(m+1)**j) for m in range(1,10))+R < F(1,10)
    a=F(633966,10**6)
    w=F(1,10**8)
    b=3-a
    def bound(func):
        u=err=F(0)
        for m in range(1,10):
            v=(-1)**(m+1)*coef(m)*func(m)
            u+=v
            err+=abs(v)*MU*(m*m+2*m+2)
        return u,err+4*R
    def prime(x):
        return bound(lambda m:(f(x,m,1)+f(3-x,m,1))/2)
    q,e=prime(a-w)
    assert q-e>0
    q,e=prime(a+w)
    assert q+e<0
    v,ev=bound(lambda m:(f(a,m,0)-f(b,m,0))/2)
    c,ec=bound(lambda m:(f(a,m,1)-f(b,m,1))/(2*(b-a)))
    d,ed=bound(lambda m:(f(a,m,0)+f(b,m,0))/2-a*b*(f(a,m,1)-f(b,m,1))/(2*(b-a)))
    # |c'|<1/4, |d'|<=3/4, Delta'(a_star)=0, |Delta''|<1/10.
    assert abs(c-C0)+ec+w/4 < EC
    assert abs(d-D0)+ed+3*w/4 < ED
    assert LOWER < v-ev-w*w/20 < v+ev+w*w/20 < UPPER
    print("Edge extremum in",dec(a-w),dec(a+w))
    print("Half range given fourth moments",dec(LOWER),dec(UPPER))
    print("Fourth-moment error in percentage points",
          dec(400*LOWER/3,False,8),dec(400*UPPER/3,True,8))


def patch_net(H):
    # Bidegree (6,6), x=3u, y=3-3u-z. Return an integer net on [0,1]^2.
    poly = defaultdict(F)
    h = {k:v for k,v in H.items() if sum(k)<=6}
    for k in [(1,1,0),(1,0,1),(0,1,1)]:
        h[k] -= C0
    h[0,0,0] = -D0
    for (i,j,k),v in h.items():
        for r in range(j+1):
            for s in range(j-r+1):
                val = v*3**i*comb(j,r)*comb(j-r,s)*3**(j-r-s)*(-3)**r*(-1)**s
                poly[i+r,k+s] += val
    net = [[sum(v*F(comb(i,r)*comb(j,s),comb(6,r)*comb(6,s))
                for (r,s),v in poly.items()) for j in range(7)] for i in range(7)]
    den = lcm(*(v.denominator for row in net for v in row))
    return den, [[int(x*den) for x in row] for row in net]


def halve(a):
    # Split a degree-6 Bernstein row. Both outputs scaled by 64.
    left, right = [], []
    for i in range(7):
        left.append(a[0] << (6-i))
        right.append(a[-1] << (6-i))
        a = [x+y for x,y in zip(a,a[1:])]
    return left,right[::-1]


def split(net,depth):
    if not depth:
        yield net
        return
    left,right = zip(*(halve(row) for row in net))
    for half in (left,right):
        yield from split(half,depth-1)


def rects(H,depth=6):
    den,net = patch_net(H)
    n = 2**depth
    den *= n**12
    val,der = F(115,10**6), F(11,10**6)
    assert val+F(75,10**8)+3*EC+ED < LOWER
    assert F(25,10**7)*4+3*EC < der
    counts = [0,0,0]
    for i,U in enumerate(split(list(zip(*net)),depth)):
        # Same u interval down to z=0.
        down = updir = True
        for j,cell in enumerate(split(list(zip(*U)),depth)):
            if j > 3*(i+1) or 3*i+2*j>3*n:
                continue
            # z is the least coordinate and y>=z. Keep all cells
            # meeting this domain, including those touching its boundary.
            assert len(cell)==7 and all(len(row)==7 for row in cell)
            # Every 19th grid index in the cover: independent power-basis center evaluation
            # versus the Bernstein value and its z derivative.
            if (i*n+j)%19==0:
                x=F(3*(2*i+1),2*n)
                z=F(2*j+1,2*n)
                y=3-x-z
                direct=sum(w*x**a*y**b*z**c for (a,b,c),w in H.items() if a+b+c<=6)
                direct-=C0*(x*y+y*z+z*x)+D0
                direct_der=sum(w*x**a*((c*z**(c-1))*y**b-(b*y**(b-1))*z**c)
                               for (a,b,c),w in H.items() if a+b+c<=6)
                direct_der-=C0*(y-z)
                assert direct*den*4096==sum(comb(6,r)*comb(6,s)*cell[r][s]
                                              for r in range(7) for s in range(7))
                assert direct_der*den*2048==sum(comb(6,r)*comb(5,s)*6*n*(cell[r][s+1]-cell[r][s])
                                                 for r in range(7) for s in range(6))
            counts[0] += 1
            lo = min(map(min,cell))
            hi = max(map(max,cell))
            diffs = [6*n*(b-a) for row in cell for a,b in zip(row,row[1:])]
            down = down and max(diffs)*der.denominator < -den*der.numerator
            updir = updir and min(diffs)*der.denominator > den*der.numerator
            if hi*val.denominator >= den*val.numerator:
                assert down, (i,j,"upper bound")
                counts[1] += 1
            if lo*val.denominator <= -den*val.numerator:
                assert updir, (i,j,"lower bound")
                counts[2] += 1
    assert all(counts)
    print("Bernstein cells, upper edge tests, lower edge tests:",counts)


def rates(H):
    center=sum(v for k,v in H.items() if sum(k)<=6)
    e=F(75,10**8)
    lo,hi=(center-e)/2,(center+e)/2
    scale=F(400,3)
    print("Center full transfer bounds",dec(2*lo,False),dec(2*hi))
    print("Covariance error in percentage points",
          dec(scale*lo,False,8),dec(scale*hi,True,8))
    print("Optimal error reduction factor",
          dec(lo/UPPER,False,6),dec(hi/LOWER,True,6))
    simple=UPPER+3*EC+ED
    noisy=simple+4*C0/1000
    assert F(15285,10000)<scale*lo<scale*hi<F(15287,10000)
    assert 98*simple<lo
    assert scale*simple<F(156,10000)
    assert scale*noisy<F(197,10000)
    print("Rounded estimator error (pp)",dec(scale*simple),
          "with 0.001 absolute noise",dec(scale*noisy))


def main():
    if not __debug__:
        raise SystemExit("Assertions must be active.")
    edge()
    p,d,H = collect()
    curvature(H)
    rects(H)
    for m,x in [(F(3),F(3,10**7)),(F(7,2),F(13,10**7)),(F(4),F(5,10**6))]:
        E=domain(p,d,H,m,x)
        assert E < {3:F(75,10**8), F(7,2):F(25,10**7),4:F(1,10**5)}[m]
    assert F(35,10000)+6*F(1,10**5)+F(1,250) < F(1,128)
    rates(H)
    print("Uniform complex errors and strict concavity verified.")


if __name__ == '__main__':
    main()
