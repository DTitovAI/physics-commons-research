"""Finite diagnostics, Python 3 standard library. The estimates are proved in proof.md."""
import math as M
from itertools import combinations
from collections import Counter

q, h = .95, 1.1
m = q*h
a, b = M.acosh(h), M.acosh(1/q)
print('gamma %.12f, two-way factor %.12f, layer ratio %.12f' %
      ((a-b)/(2*a), M.exp(a-b), M.exp(2*a)))
print('card exponent examples %.8f, %.8f' %
      (M.log(1.0355)/M.log(109), M.log(m)/(2*M.log(h))))

def check_walks():
    n = 5
    pairs = list(combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        adj = [[] for _ in range(n)]
        for bit, (i, j) in enumerate(pairs):
            if (mask >> bit) & 1:
                adj[i].append(j)
                adj[j].append(i)
        # Independent counts with explicit last edge, grouped by end vertex.
        for root in range(n):
            v = Counter({(-1, root):1})
            prev, last = [0]*n, [int(i == root) for i in range(n)]
            for k in range(1, 9):
                nxt = Counter()
                for (i,j), mult in v.items():
                    for l in adj[j]:
                        if l != i:
                            nxt[j,l] += mult
                counts = [0]*n
                for (_,j), mult in nxt.items():
                    counts[j] += mult
                for j in range(n):
                    value = sum(last[i] for i in adj[j])-(len(adj[j])-1)*prev[j]
                    assert counts[j] == value-int(k==2 and root==j)
                prev, last, v = last, counts, nxt
    print('Nonreturning walk identity, 1024 labeled graphs, 5 roots, 8 lengths OK')

def check_tangent():
    count = 0
    for d in [2,3,5,11,57,250,10**4,10**6,10**9]:
        Q = q/(1+1.e-4/d)
        x, y = M.acosh(m/Q), M.acosh(1/Q)
        r = 2*x/(x-y)
        assert 7.3601 < r < 7.3647
        assert (a-b)/(2*a)-1/r > .0001/d
        for s in [1.25,r/5,r/4,r/3,r/2,2,r-1,r]:
            t = abs(1-2/s)
            B = t*M.sinh(t*x)/M.sinh(x)
            A = M.cosh(t*x)-B*M.cosh(x)
            if s < r:
                assert A*Q+B*m < 1
            else:
                assert abs(A*Q+B*m-1)<1.e-13
            grid = [M.exp(i/6) for i in range(-60,61)] + [0.]
            def phi(z):
                return min(z**(s-1),z) if s==r else z**(s-1)
            for u in grid:
                for v in grid:
                    U,V = u*phi(u),v*phi(v)
                    slack = 2*A*M.sqrt(U*V)+B*(U+V)-u*phi(v)-v*phi(u)
                    assert slack >= -1.e-12*(U+V)
                    if s==r and max(u,v)>=100:
                        assert slack >= 1.e-6*(U+V)
                    count += 1
    print('Power and truncated tangent tests',count,'OK')

def check_layers():
    for D in (200,257,1000,10**5,10**7):
        A, B = M.floor(D*M.exp(a)/2), M.floor(D*M.exp(-a)/2)
        assert A+B <= h*D and A*M.exp(-a)+B*M.exp(a)<=D
        alpha, beta = q*A/D, q*(B-1)/D
        t = 2*alpha/(1+M.sqrt(1-4*alpha*beta))
        assert abs(alpha/t+beta*t-1)<1.e-14
        assert 1.05<t<1.15 and m*t/2<1
        N = 100*D
        for _ in range(101):
            R = (A*N+B-1)//B
            assert 2*N<=R<=3*N and (B-1)*R<A*N<=B*R
            N=R
        # Expected free first hits at H and tilted hit probability independently.
        H=60
        u = [1.]+[0.]*H
        v = u.copy()
        hits, prob = 0.,0.
        for _ in range(8*H):
            hits += alpha*u[H-1]
            prob += alpha/t*v[H-1]
            u = [alpha*(u[j-1] if j else 0)+beta*u[j+1] for j in range(H)]+[0.]
            v = [alpha/t*(v[j-1] if j else 0)+beta*t*v[j+1] for j in range(H)]+[0.]
        assert abs(hits/t**H-prob)<1.e-12 and .2<prob<1.
        print('D',D,'A',A,'B',B,'tilted hit probability %.8f'%prob)
    # A finite layer pair with an independently checkable contraction.
    # Types i<B and j<A, cyclic fibers of prime size P.
    # Match (i,x) to (j,x+ij mod P) at each pair of types.
    # Constant Fourier mode is rank one. Each nonconstant mode is a
    # submatrix of an unnormalized Fourier matrix, norm at most sqrt(P).
    D,P = 257,331
    A, B = M.floor(D*M.exp(a)/2), M.floor(D*M.exp(-a)/2)
    assert all(P%i for i in range(2,M.isqrt(P)+1))
    assert P>=A>B and B*P>=100*D and 16*P<B*B
    assert all(len({j*i%P for i in range(P)})==P for j in range(1,P))
    print('Finite simple layer pair',B*P,A*P,'contraction at most %.8f'%(M.sqrt(P)/B))

check_walks()
check_tangent()
check_layers()
