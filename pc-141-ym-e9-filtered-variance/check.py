"""Finite checks of the abstract examples and algebra in proof.md, Python 3."""
from fractions import Fraction as F
from itertools import product
from math import sqrt
from random import Random

if not __debug__:
    raise RuntimeError("Use ordinary assertions")

def mat(n, m, f):
    return [[f(i, j) for j in range(m)] for i in range(n)]

def tr(X):
    return sum(X[i][i] for i in range(len(X)))

def transpose(X):
    return list(map(list, zip(*X)))

def mul(X, Y):
    assert len(X[0]) == len(Y)
    return [[sum(a*b for a, b in zip(row, col))
             for col in zip(*Y)] for row in X]

def chain(X, *args):
    for arg in args:
        X = mul(X, arg)
    return X

def scale(c, A):
    return [[c*x for x in row] for row in A]

def plus(*args):
    return mat(len(args[0]), len(args[0][0]),
               lambda i, j: sum(A[i][j] for A in args))

def minus(X, Y):
    return plus(X, scale(-1, Y))

def diag(v):
    return mat(len(v), len(v), lambda i, j: v[i] if i == j else F(0))

def norm2(X):
    return sum(x*x for row in X for x in row)

def psd2(X):
    (a,b),(c,d) = X
    return b == c and a >= 0 and d >= 0 and a*d >= b*b

def four_slab():
    rng = Random(45129)
    bad = 0
    for case in range(24):
        a = [F(1), F(3,4), F(1,2)] if case % 2 else [F(1),F(15,16),F(7,8)]
        M, r, n = 32, 1, 2
        def T(v):
            return diag([x**v for x in a])
        Z = tr(T(M))
        Q = tr(T(2*M))/Z**2
        assert Q <= 1/Z
        A = [mat(3,3,lambda i,j: F(rng.randint(-3,3),4)) for _ in range(2)]
        terms = [(n,2),(n+2,-3),(n+4,2 if case % 3 else 1)]
        def B(i,j,v):
            return chain(transpose(A[i]),T(v),A[j])
        def K(i,j):
            pieces = []
            for v,c in terms:
                g = M//2-2*r-v
                assert g > 0 and g%2 == 0
                pieces.append(scale(c,chain(T(g//2),B(i,j,v),T(g//2))))
            return plus(*pieces)  # multiplied by sqrt(Z)
        def m(i,j):
            return sum(c*tr(mul(T(M-2*r-v),B(i,j,v))) for v,c in terms)/Z
        def h(i,j,s,t):
            return sum(c*d*tr(chain(T(M//2-2*r-(v+w)//2),B(i,j,v),
                                   T(M//2-2*r-(v+w)//2),B(s,t,w)))
                       for (v,c),(w,d) in product(terms,repeat=2))/Z
        D = mat(2,2,m)
        G = mat(2,2,lambda i,j: sum(c*B(i,j,v)[0][0] for v,c in terms))
        assert D == mat(2,2,lambda i,j: tr(mul(T(M//2),K(i,j)))/Z)
        assert G == mat(2,2,lambda i,j: K(i,j)[0][0])
        R = [[minus(K(i,j),scale(D[i][j],T(M//2))) for j in range(2)] for i in range(2)]
        C = mat(2,2,lambda i,j: sum(tr(mul(R[i][l],R[l][j])) for l in range(2))/Z)
        assert C == minus(mat(2,2,lambda i,j: sum(h(i,l,l,j) for l in range(2))),mul(D,D))
        Csum = norm2(plus(R[0][0],R[1][1]))/Z
        assert Csum == sum(h(i,i,j,j) for i,j in product(range(2),repeat=2))-tr(D)**2
        err = mul(minus(G,D),minus(G,D))
        assert psd2(C) and psd2(minus(scale(Z-1,C),err))
        assert (tr(G)-tr(D))**2 <= (Z-1)*Csum
        assert psd2(minus(scale(1/Q-1,C),err))
        if not psd2(minus(diag([err[0][0],err[1][1]]),err)):
            bad += 1
    assert bad
    print("Periodic two- and four-slab identities and bounds: 24 exact rational cases")
    print("Full squared errors exceeding their diagonal in some direction:",bad)

def sharpness():
    for p in (F(2,3),F(51,100),F(50001,100000)):
        Q = p*p+(1-p)**2
        var = p*(1-p)
        assert (1-p)**2 == (1/p-1)*var <= (1/Q-1)*var
        assert (1-p)**2 > (1-p)*var  # intentionally omit the division
    a = F(3,4)
    H = [[1,a],[a,1]]
    for s in [1,-1,1j,-1j]:
        value = ((H[0][0]+s*H[0][1])+s.conjugate()*(H[1][0]+s*H[1][1]))/2
        assert value == 1+a*s.real
    print("Two-level equality, missing factor and four relative phases: passed")

def rank_check():
    count = 0
    dropped = 0
    # sqrt(B) diagonal. sqrt(G) ranges over rational rotations, including rank losses.
    for a,b in [(F(1),F(1)), (F(3),F(2)), (F(4), F(1,10))]:
        B = diag([a*a,b*b])
        iroot = diag([1/a,1/b])
        for u,v in [(F(0),F(0)), (a,F(0)), (a,b/2), (a,b), (b,a)]:
            for c,s in [(1,0),(0,1),(F(3,5),F(4,5)),(F(12,13),F(5,13))]:
                R = [[c,-s],[s,c]]
                W = chain(R,diag([u,v]),transpose(R))
                G = mul(W,W)
                err = norm2(mul(minus(G,B),iroot))
                assert norm2(minus(W,diag([a,b]))) <= err
                rank = 0 if err >= tr(B) else 1 if err >= b*b else 2
                assert rank <= int(u>0)+int(v>0)
                if rank == 1:
                    dropped += 1
                C = diag([a if rank else 0,b if rank==2 else 0])
                assert tr(B)-norm2(C) <= err
                assert norm2(minus(W,C)) <= 4*err
                count += 1
    assert dropped > 0
    print("Rank and square-root checks:", count, "exact cases,",dropped,"rank-one tables")

def ladder():
    for k in (4,7,12):
        q = 4.**(-k)
        eps = 1/k
        expected = (1+q)/(1-q)
        for N in (31,32,1001,1002,200001,200002):
            s = q**(1/N)
            w = 1/(1+(N-1)*s)
            p = (1-q)/(1-q**(N+1))
            last = p*q**N
            Q = (1+(N-1)*s*s)*w*w * p*p*(1-q**(2*N+2))/(1-q*q)
            bias = (-1)**N * eps
            mean = (1-last)*(1+w*bias)
            # Law of total variance, avoiding loss of significance.
            var = (1-last)*w*(1-w)*eps**2 + last*(1-last)*(1+w*bias)**2
            cost = ((abs(mean-1)+sqrt((1/Q-1)*var))/2)**2
            assert ((1+bias-mean)/4)**2 <= (1/Q-1)*var/16 + 1e-14
            assert ((sqrt(1+bias)-1)/2)**2 <= 4*cost
            if N > 200000:
                assert abs(N*w*p-(1-q)) < 0.0001
                assert abs(N*Q-1/expected) < 0.0001
                assert abs(cost/(expected*eps**2/4)-1) < 0.0002
            if N==200002:
                print("k=%d  N*p0=%.7f  N*purity=%.7f  cost / limit=%.7f" %
                      (k,N*w*p,N*Q,cost/(expected*eps**2/4)))
        assert 0.5 > 2**(-1-1/k)
    print("Distinct inner time ratios and alternating norms: passed")


def shifted():
    # Remove a path between m and m+2 by translating the entire two-slab block.
    scale_factor = lambda gap: F(17,9)-F(4,9)*(F(2)**gap+F(2)**(-gap))
    assert scale_factor(0)==1 and scale_factor(2)==scale_factor(-2)==0
    assert F(17,9)-F(4,9)*F(4) != 0
    # Independent matrix check: equal-margin kernels with T^(N/2) diagonal 2^(-m/2).
    # Here T^N has entries 2^(-m), use k=6, v=2N and g/2=2N.
    n=5
    A=mat(n,n,lambda i,j: int(abs(i-j)==1))
    def at(t):
        return diag([F(2)**(-i*t) for i in range(n)])
    def term(j):
        return chain(at(2+j),A,at(2),A,at(2-j))
    K=plus(scale(F(17,9),term(0)),scale(F(-4,9),term(-1)),scale(F(-4,9),term(1)))
    assert term(0)[0][2] != 0
    assert K!=diag([F(2)**(-5*m)*(F(m<n-1,4)+4*int(m>0)) for m in range(n)])
    assert K==diag([F(2)**(-6*m)*(F(m<n-1,4)+4*int(m>0)) for m in range(n)])
    # A finite filter vanishing at -1, with rounding error amplified by sqrt(N).
    for N in (255,511,1023,2047):
        h = 2*(N//4)/N
        assert abs(2**h-sqrt(2))*sqrt(N) < 2/sqrt(N)
    print("Signed shifts, nonzero unshifted path, reverse response and rounding: passed")

def root_test():
    def polynomial(roots):
        a=[F(1)]
        for x in roots:
            a=[u-x*v for u,v in zip(a+[F(0)],[F(0)]+a)]
        return a
    def at(a,x):
        z=0
        for c in a:
            z=z*x+c
        return z
    def powers(a):
        d=len(a)-1
        p=[F(d)]
        for i in range(1,d+1):
            p.append(-sum(a[j]*p[i-j] for j in range(1,i))-i*a[i])
        return p
    for J in [1,2,6,12,24,48]:
        d=J+1
        # Rational sample radii for finite sign checks, not the asymptotic xi.
        roots=[F(1)]+[F(i,16*d) for i in range(1,d)]
        a=polynomial(roots)
        delta=F(1,64*d)
        intervals=[(x-delta,x+delta) for x in roots[1:]]+[(1-delta,F(1))]
        h=min(abs(at(a,x)) for pair in intervals for x in pair if x!=1)/2
        b=a[:-1]+[a[-1]+h]
        assert all(0<u<v<=1 and at(b,u)*at(b,v)<0 for u,v in intervals)
        left=powers(a)
        right=powers(b)
        assert left==[sum(x**j for x in roots) for j in range(d+1)]
        assert left[:d]==right[:d] and left[d]-right[d]==d*h
        assert at(b,1)==h
    # The minimax costs in Section 9: enumerate a rational grid for the first.
    t=[F(i,80) for i in range(81)]
    def cost(a,b):
        return a*a+b*b+F(1,4)-min(a,b)
    assert min(cost(a,b) for a,b in product(t,repeat=2))==F(1,8)
    assert cost(F(1,4),F(1,4))==F(1,8)
    u=1/(2*sqrt(2))
    assert abs(2*u*u-0.25)<1e-15 and abs(cost(u,u)-(2-sqrt(2))/4)<1e-15
    print("Root intervals and exact matching through J=1,2,6,12,24,48; next powers differ")
    print("Squared costs: 1/8 and (2-sqrt(2))/4")

if __name__ == "__main__":
    four_slab()
    sharpness()
    rank_check()
    ladder()
    shifted()
    root_test()
    print("Finite examples only. No Wilson trajectory verified.")
