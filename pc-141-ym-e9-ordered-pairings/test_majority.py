"""Finite controls for majority.md. Exact rational comparisons unless explicitly noted."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from math import isclose
assert __debug__

def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

def tr(a):
    return sum(row[j] for j,row in enumerate(a))

def times(terms):
    a=terms[0]
    for b in terms[1:]:
        a=mul(a,b)
    return a

def eye(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]

def higher():
    # A double source, distinct destinations and noncommuting restrictions.
    E=(0,1,1,3)
    A=[[Q(x,5) for x in row] for row in [[2,1,3,-1],[3,-2,2,0],[5,1,0,1],[1,3,1,2]]]
    m=3
    M=21
    n=2
    g=(4,5,6)
    assert m*n+sum(g)==M
    inds=range(len(E))
    Z=sum(Q(2)**(-e*M) for e in E)
    table=defaultdict(Q)
    # Direct six-index cyclic expansion. k_j after B_j carries g_j.
    for src in product(inds,repeat=m):
        for dst in product(inds,repeat=m):
            wt=Q(1,Z)
            for j in range(m):
                wt*=A[dst[j]][src[j-1]]*A[dst[j]][src[j]]
                wt*=Q(2)**(-E[src[j]]*g[j]-E[dst[j]]*n)
            key=tuple(E[i]-E[src[-1]] for i in dst+src[:-1])
            table[key]+=wt
    for dn,dg in [((0,0,0),(0,0)),((1,0,-1),(1,-1)),((1,1,-1),(-1,1))]:
        gaps=list(g)
        gaps[0]+=dg[0]
        gaps[1]+=dg[1]
        gaps[2]-=sum(dn)+sum(dg)
        assert min(gaps)>0
        def T(q):
            return [[Q(i==j)*Q(2)**(-q*E[i]) for j in inds] for i in inds]
        trace=tr(times([times([list(zip(*A)),T(n+dn[j]),A,T(gaps[j])]) for j in range(m)]))/Z
        assert trace==sum(w*Q(2)**(-sum(x*y for x,y in zip(f,dn+dg))) for f,w in table.items())
    def X(e,w):
        block=[i for i in inds if E[i]==e]
        dest=[j for j in inds if E[j]==e+w]
        return [[Q(2)**(-n*w)*sum(A[j][a]*A[j][b] for j in dest) for b in block] for a in block]
    assert mul(X(1,-1),X(1,2))!=mul(X(1,2),X(1,-1))
    freqs=sorted({e-h for e in E for h in E})
    total=0
    mismatch=0
    for ws in product(freqs,repeat=m):
        rhs=Q(0)
        diag=Q(0)
        for e in sorted(set(E)):
            L=[X(e,w) for w in ws]
            rhs+=Q(2)**(-M*e)*tr(times(L))/Z
            diag+=Q(2)**(-M*e)*sum(L[0][i][i]*L[1][i][i]*L[2][i][i] for i in range(len(L[0])))/Z
        assert table.get(ws+(0,0),Q(0))==rhs
        mismatch+=int(diag!=rhs)
        total+=1
    assert mismatch>0
    print('Third moment:',total,'frequency triples and 3 real gap changes agree exactly.')
    print('Omitting cross terms at a double source changes',mismatch,'triple coefficients.')

def reading(copies,ops,gaps):
    # Time units are L_k / 8 for these tests. Energies in units 1/k.
    # k is a multiple of 8. For arbitrary fractional powers we count the
    # total exponent around each loop before reducing the radical 2^(1/8).
    assert sum(gaps)==8
    buckets=[Q(0) for _ in range(8)]
    n=len(ops)
    for shift,gap,multi in copies:
        for indices in product((0,1),repeat=n):
            w=Q(multi)
            for j in range(n): w*=ops[j][indices[j-1]][indices[j]]
            q,r=divmod(-8*shift-gap*sum(i*t for i,t in zip(indices,gaps)),8)
            buckets[r]+=w*Q(2)**q
    return tuple(buckets)

def boundary():
    A=[[0,0],[1,0]]
    B=[[0,1],[0,0]]
    C=[[2,-3],[1,5]]
    identity=eye(2)
    num=0
    for k in (8,16,32,64):
        even=((0,k,1),(1,k+2,2))
        odd=((0,k+2,1),(1,k,2))
        z=2+Q(1,2**k)+Q(1,2**(k+2))
        assert all(reading(v,[identity],[8])==(z,)+(0,)*7 for v in (even,odd))
        def support(v):
            return {s+j*h for s,h,d in v for j in [0,1]}-{0}
        assert support(even)&support(odd)=={1}
        for ops in product((A,B,C),repeat=4):
            for gaps in ((1,2,2,3),(2,2,2,2)):
                assert reading(even,ops,gaps)==reading(odd,ops,gaps)
                num+=1
        assert 1/z<Q(1,2)
        assert Q(1,2)-1/z<Q(1,2**k)
        # Spectator with weight 1/2 relative to the visible system.
        zs=Q(3,2)*(1+Q(1,2**k))
        active=((0,k,1),(1,k,1))
        other=((0,k,1),(4,k,8))
        for v in (active,other):
            assert reading(v,[identity],[8])==(zs,)+(0,)*7
        assert 1/zs>Q(3,5)
        assert reading(active,[A,B,C,C],[1,2,3,2])==reading(other,[A,B,C,C],[1,2,3,2])
        values=[sum(float(Q(2)**(-s-j*h)/zs)**(1/3)*d for s,h,d in v for j in (0,1)) for v in (active,other)]
        assert max(values)<5 and values[1]-values[0]>1
    print('Boundary:',num,'exact matching four-insertion traces. Only shared positive energy is 1/k.')
    print('Majority: vacuum weight above 3/5 on all tested volumes. Different bounded cube-root sums.')

def simultaneous():
    d=41
    families=[[Q(int(i!=j),d-1) for i in range(d)] for j in range(d)]
    worst=max(sum(abs(x-y) for x,y in zip(f,families[0])) for f in families)
    moved=sum(max(abs(x-y) for x in col) for y,col in zip(families[0],zip(*families)))
    assert worst==Q(2,d-1) and moved==Q(d,d-1)
    print('Moving omitted frequency: max of sums',worst,'versus sum of maxima',moved)
    assert (Q(3,7)-Q(1,3))*Q(7,8)==Q(1,12)
    # Finite noncommuting compressed Gram bounds in the two retained dimensions.
    from math import sqrt
    def root(R):
        t=sqrt(R[0][0]*R[1][1]-R[0][1]**2)
        return [[(R[i][j]+int(i==j)*t)/sqrt(tr(R)+2*t) for j in range(2)] for i in range(2)]
    S=[[3.,0.],[0.,1.]]
    for eps in (1/16,1/1024,1/65536):
        D=[[3.,eps],[eps,1.]]
        assert mul(D,S)!=mul(S,D)
        R=root(D)
        assert all(isclose(x,y,abs_tol=1e-13)for a,b in zip(mul(R,R),D) for x,y in zip(a,b))
        cost=sum((x-y)**2 for a,b in zip(R,root(S))for x,y in zip(a,b))
        assert 0<cost<=2*eps
    print('Tail exponent 1/12 exact. Unordered square-root checks passed (floating point).')

if __name__=='__main__':
    higher()
    boundary()
    simultaneous()
