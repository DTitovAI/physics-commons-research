"""Finite checks with rational arithmetic and unit phases on four roots."""
from itertools import combinations, product
from fractions import Fraction as F
from math import prod, gcd
from functools import reduce

# Unnormalized Bell vectors in 00,01,10,11 order.
bell = [(1,0,0,1), (1,0,0,-1), (0,1,1,0), (0,1,-1,0)]
phase = [1j,-1j,1,-1]


def hops(x,L):
    for rank,r in enumerate(x):
        for s in (r-1,r+1):
            if 0<=s<L and s not in x:
                yield rank, x[:rank]+(s,)+x[rank+1:]


def physical_test(L=6,M=2):
    # Ordered internal spins are represented in the computational basis.
    spins = list(product(range(4),repeat=M))
    count = 0
    for word in spins:
        vec = {s:prod(bell[w][i] for w,i in zip(word,s)) for s in spins}
        assert sum(x*x for x in vec.values())==2**M
        for j in range(M):
            for b in range(4):
                for s in spins:
                    value2 = bell[b][s[j]] * sum(
                        bell[b][i]*vec[s[:j]+(i,)+s[j+1:]] for i in range(4))
                    assert value2 == 2*vec[s]*(word[j]==b)
        def gauge(x):
            return prod(phase[b] for j,b in enumerate(word)
                        if x[2*j]+1==x[2*j+1])
        for x in combinations(range(L),2*M):
            for a,y in hops(x,L):
                # Recognition from a single three-site move.
                k = a^1
                old = abs(x[a]-x[k])==1
                new = abs(y[a]-y[k])==1
                z = phase[word[a//2]]
                local = z if new else (z.conjugate() if old else 1)
                assert local*gauge(x)==gauge(y)
                count+=1
    print("Bell projector and contact gauge tests,",count,"directed word moves")


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def dephase(adj,diag,full=None):
    # On real matrices T=[H,.] is self-adjoint in Frobenius inner product.
    # Remove the projection onto span(TA,T^2 A,...), using orthogonal
    # integer vectors. No energy eigenvectors or time extrapolation.
    n = len(adj)
    def T(v):
        return [sum(v[j*n+b] for j in adj[a])-sum(v[a*n+j] for j in adj[b])
                for a in range(n) for b in range(n)]
    A = full if full is not None else [int(i==j)*diag[i] for i in range(n) for j in range(n)]
    B = list(map(F,A))
    v = T(A)
    basis = []
    while any(v):
        div = reduce(gcd,v)
        v = [a//div for a in v]
        assert all(dot(v,u)==0 for u in basis)
        basis.append(v)
        c = F(dot(A,v),dot(v,v))
        if c: B = [a-c*b for a,b in zip(B,v)]
        v = T(v)
        for u in basis[-2:]:
            d = dot(u,v)
            if d:
                t = dot(u,u)
                v = [a*t-b*d for a,b in zip(v,u)]
    assert not any(T(B))
    return B[::n+1] if full is None else B


def moment_kernel(adj):
    """Transition probabilities after dephasing. No energy roots needed."""
    d = len(adj)
    powers = [[int(i==j) for i in range(d) for j in range(d)]]
    for k in range(d):
        v = powers[-1]
        powers.append([sum(v[a*d+j] for a in adj[i]) for i in range(d) for j in range(d)])
    moments = [sum(v[::d+1]) for v in powers] + [dot(powers[-1],v) for v in powers[1:]]
    # Incremental inversion of a positive trace Gram matrix.
    def invert(seq,limit):
        inv = []
        for r in range(limit):
            b = seq[r:2*r]
            w = [dot(row,b) for row in inv]
            pivot = seq[2*r]-dot(w,b)
            if pivot==0:
                return inv,w
            assert pivot>0
            u = [-x for x in w]+[F(1)]
            inv = [[(inv[i][j] if i<r and j<r else 0)+x*y/pivot
                    for j,y in enumerate(u)] for i,x in enumerate(u)]
        return inv,None
    old,c = invert(moments,d+1)
    r = len(old)
    assert c is not None and all(x.denominator==1 for x in c)
    c = list(map(int,c))
    assert all(x==dot(row,c) for row,x in zip(zip(*powers[:r]),powers[r]))
    # Newton sums for the monic MINIMAL polynomial x^r - sum_j c[j] x^j.
    s = [r]
    for k in range(1,2*r-1):
        v = sum(c[r-a]*s[k-a] for a in range(1,min(k,r+1)))
        if k<=r: v += k*c[r-k]
        s.append(v)
    g,_ = invert(s,r)
    from math import lcm
    den = lcm(*(x.denominator for row in g for x in row))
    G = [[int(x*den) for x in row] for row in g]
    # Contract diagonal observables against the same transition matrix.
    out = []
    for row in zip(*powers[:r]):
        w = [dot(row,v) for v in G]
        out.append(F(dot(row,w),den))
    K = [out[i*d:(i+1)*d] for i in range(d)]
    assert min(out)>=0 and all(sum(row)==1 for row in K)
    return r,K


def window_tests():
    from functools import lru_cache
    from collections import Counter
    from math import comb

    # Compare open-chain gaps exactly in the power basis of exp(pi*i/h).
    def divide(a,b):
        a = list(a)
        q = [0]*(len(a)-len(b)+1)
        for i in reversed(range(len(q))):
            t = a[i+len(b)-1]
            q[i] = t
            if t:
                for j,z in enumerate(b):
                    a[i+j] -= t*z
        return q,tuple(a[:len(b)-1])

    @lru_cache(None)
    def cyclo(m):
        poly = [-1]+[0]*(m-1)+[1]
        for d in range(1,m):
            if m%d==0:
                poly,rest = divide(poly,cyclo(d))
                assert not any(rest)
        return poly

    mx = 0
    best = None
    for h in list(range(3,66))+[90,105]:
        base = cyclo(2*h)
        modes = []
        for i in range(1,h):
            v = [0]*(2*h)
            v[i]=v[2*h-i]=1
            modes.append(divide(v,base)[1])
        assert len(set(modes))==h-1
        mult = Counter(tuple(u-v for u,v in zip(a,b))
                       for a in modes for b in modes if a!=b)
        count = max(mult.values())
        assert count<=6
        if count>mx:
            mx = count
            best = h-1
    print("Largest nonzero gap count in sample",mx,"first at L",best)
    # Independent example of the bound in a fixed-number stationary ensemble.
    for L,N in [(80,20),(200,20),(800,20),(400,40),(1000,200)]:
        k = (9*(L+1)+N-1)//N
        alpha = F(N*k,L+1)
        assert k<L and alpha>=9
        # Uniform mixture of all position configurations in one word.
        p = 1-sum(F(comb(k,i)*comb(L-k,N-i),comb(L,N)) for i in range(3))
        assert 2*p >= 4*alpha/(2*alpha+81) >= F(4,11)
        print("Uniform-sector check L,N,k =",L,N,k,"guaranteed gap >= 4/11")
    # Verify every possible alternating substring with at least 3 ranks
    # contains a designated AB in particle order.
    assert all("AB" in ("AB"*32)[s:s+3] for s in range(62))


def test():
    window_tests()
    physical_test()
    # Check every initial position and probe location in Eq. (5).
    for L in range(2,13):
        adj = [[k for k in range(L) if abs(k-j)==1] for j in range(L)]
        for j in range(L):
            diag = dephase(adj,[int(k==j) for k in range(L)])
            assert diag == [F(2+(k==j)+(k+j==L-1),2*(L+1)) for k in range(L)]
    print("One-body dephasing at lengths 2 through 12, all sites OK")
    # Test the actual three-site witness, including degenerate many-body energies.
    for L,N in [(6,4),(9,8),(10,8)]:
        xs = list(combinations(range(L),N))
        index = {x:i for i,x in enumerate(xs)}
        adj = [[index[y] for _,y in hops(x,L)] for x in xs]
        rank,K = moment_kernel(adj)
        if rank<len(xs):
            # With the multiplicity-weighted inverse, the dephased identity
            # would instead have trace r, by contraction with the first Gram.
            assert sum(map(sum,K))==len(xs)>rank
        gaps = []
        for j in range(L-2):
            full = [int(all(k in x for k in range(j,j+3))) for x in xs]
            av = [dot(row,full) for row in K]
            if L<10: assert av==dephase(adj,full)
            for x,r in zip(xs,av):
                assert 0<=r<=1
                bound = sum(F(2*N+(k in x)+(L-1-k in x),2*(L+1))
                            for k in range(j,j+3))-2
                assert r >= bound
                gaps.append(2*r)
        print("L",L,"N",N,"distinct energies",rank,"placement/input checks",len(gaps),
              "minimum gap",min(gaps),"unclipped simple bound",6*F(N,L+1)-4)
    # Dynamic enumeration of block occupancies at every even m=2,...,100.
    states = {(0,0)}
    blocks = 0
    for m in range(2,101,2):
        k,tail = divmod(2*m,8)
        while blocks < k:
            states = {(s+b,r+int(b>=3)) for s,r in states for b in range(9)}
            blocks+=1
        least = min(r for s,r in states if s+tail>=m)
        assert m<=2*k+6*least+tail
        if m==100:
            assert least>0
            print("m",m,"minimum good blocks",least,"of",k)
    # The whole equal-energy block must survive an exact degeneracy.
    # A path of length three and a disconnected site share a zero energy.
    H = [[1],[0,2],[1],[]]
    assert dephase(H,[1,0,0,0]) == [F(3,8),F(1,4),F(3,8),0]
    K = [0]*16
    K[3]=K[12]=1
    av = dephase(H,[],K)
    assert av[3]==F(1,2) and av[11]==-F(1,2)
    print("Movable-window occupancy and degenerate coherence OK")


if __name__=='__main__':
    test()
