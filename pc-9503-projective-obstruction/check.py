"""Tests for the exact formulas and an optional dense geometry cross-check."""
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction as F
from math import factorial, comb
from collections import Counter

def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))

def phi(v):
    return 2*sum(x*x for x in v)+5*sum(v)-18

def low(t):
    key=tuple(sorted(t,reverse=True))
    return F({(0,0,0):1,(2,0,0):2,(4,0,0):16,(2,2,0):1,
              (1,1,1):F(5,4)}.get(key,0))

def monomials(d):
    return [p for p in product(range(d+1),repeat=3) if sum(p)<=d]

def ldlt(A):
    A=[list(row) for row in A]
    diag=[]
    for i in range(len(A)):
        v=A[i][i]
        assert v>0
        diag.append(v)
        for j in range(i+1,len(A)):
            for k in range(i+1,len(A)):
                A[j][k]-=A[j][i]*A[i][k]/v
    return diag

def profile(k):
    D=4*k
    N=(D+1)**3
    b=2*(128*N-1).bit_length()
    B=2**b
    assert B//4<(128*N)**2<=B
    assert 8*3*D*2 < B**5-3*D
    for j in range(1,D-1):
        assert phi((j+2,0,0))==2*j*j+13*j
        assert phi((j+2,0,0))-2*j*(D+7)<=-5*j
    assert 1+3-4*F(5,4)==-1
    print('level, D, log2(B), -log2(eps):',k,D,b,b*(D+7))
    return D,B,b*(D+7)

def extension_test():
    D,B,e=profile(2)
    E=monomials(D)
    lowbasis=monomials(2)
    piv=ldlt([[low(plus(a,b))-F(a==b,8) for b in lowbasis] for a in lowbasis])
    print('minimum exact LDL pivot after subtracting I/8:',min(piv))
    def moment(alpha):
        if sum(alpha)<=4:
            return low(alpha)
        if any(x%2 for x in alpha):
            return F(0)
        return F(B**phi(tuple(x//2 for x in alpha)))
    assert all(phi(a)<=0 for a in lowbasis)
    for a in E:
        if sum(a)<3:
            continue
        assert phi(a)>=3
        for b in E:
            if a==b:
                continue
            v=moment(plus(a,b))
            assert v*v*B <= moment(plus(a,a))*(moment(plus(b,b)) if sum(b)>2 else 1)
    print('all mixed or high off-diagonal positions checked on',len(E),'monomials')
    def weighted(r,terms):
        val=F(0)
        for a in monomials(r):
            j=sum(a)
            c=factorial(r)//(factorial(r-j)*factorial(a[0])*factorial(a[1])*factorial(a[2]))
            t=tuple(2*x for x in a)
            val+=F(c,2**(2*j*e))*sum(v*moment(plus(t,h)) for h,v in terms)
        return val
    one=[((0,0,0),1)]
    f=one+[((0,2,2),1),((2,0,2),1),((2,2,0),1),((1,1,1),-4)]
    Z=weighted(D,one)
    gap=weighted(D-2,f)
    assert Z>=1 and F(-3,2)<gap<F(-1,2) and gap/Z<0
    print('level 2 rational numerator in (-3/2,-1/2), normalization >= 1')
    # An unscaled quartic test loses the separation.
    unscaled=[(a,F(v,2**(e*sum(a)))) for a,v in f]
    assert weighted(D-2,unscaled)>0
    print('unscaled quartic misses the separation')

def algebra():
    # Independent polynomial calculation on the ten upper-triangular coordinates.
    # The polarization uses ordinary transpose in the second term of symmetrization.
    pairs=list(combinations_with_replacement(range(4),2))
    assert len(pairs)==len(list(combinations(range(5),2)))==10
    mon=lambda i,j: tuple(sorted((i,j)))
    read=set()
    for a,b in pairs:
        for c,d in pairs:
            read.add(tuple(sorted((a,b,c,d))))
        # For X = u u^T all ten coefficients of (6) vanish identically.
        terms=Counter()
        for i in range(4):
            terms[tuple(sorted(mon(i,a)+mon(i,b)))]+=1
            terms[tuple(sorted(mon(i,i)+mon(a,b)))]-=1
        assert not any(terms.values())
    assert len(read)==comb(7,4)==35
    assert F(1)-F(15,32)==F(17,32)>0
    print('10 identities, 35 quartic coordinates, block Gram lower bound 17/32')

def dense():
    import numpy as np
    pairs=list(combinations_with_replacement(range(4),2))
    basis=[]
    for i,j in pairs:
        U=np.zeros((4,4))
        U[i,j]=U[j,i]=1 if i==j else 1/np.sqrt(2)
        basis.append(U)
    def vec(X):
        return np.array([np.sum(U*X) for U in basis])
    def form(X,Y):
        M=X.conj().T @ Y
        return (M+M.T)/2 - np.trace(X).conjugate()*Y
    G=np.eye(60)
    sl=lambda i: slice(10*i,10*(i+1))
    for j in range(1,6):
        G[sl(0),sl(j)]=G[sl(j),sl(0)]=np.eye(10)/32
    rng=np.random.default_rng(9503)
    X,Y=[rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)) for _ in range(2)]
    X=X+X.T
    Y=Y+Y.T
    for (i,j),ab in zip(combinations(range(1,6),2),pairs):
        A=np.array([[form(U,V)[ab] for V in basis] for U in basis])
        assert abs(vec(X).conj() @ A @ vec(Y)-form(X,Y)[ab])<1e-11
        G[sl(i),sl(j)]=A/32
        G[sl(j),sl(i)]=A.T/32
    L=np.linalg.cholesky(G).T
    T=[L[:,sl(i)] for i in range(6)]
    assert np.max(abs(L.T @ L-G))<1e-12
    assert np.linalg.eigvalsh(G)[0]>=17/32
    print('60-dimensional block isometries and ten complex pairings passed')
    for h in range(7):
        u=rng.normal(size=4)
        X=np.outer(u,u)
        w=vec(X)
        w=w/np.linalg.norm(w)
        p=np.outer(w,w)
        P=[T[0] @ (np.eye(10)-p) @ T[0].T]+[C @ p @ C.T for C in T[1:]]
        P.append(np.eye(60)-sum(P))
        assert [round(np.trace(A)) for A in P]==[9,1,1,1,1,1,46]
        for i,j in product(range(7),repeat=2):
            assert np.max(abs(P[i] @ P[j]-int(i==j)*P[i]))<1e-12
        assert np.max(abs(T[1].T @ P[1] @ T[1]-p))<1e-12
    print('7 tuples, all 343 ordered projector products, ranks and compression passed')

if __name__=='__main__':
    import sys
    if '--dense' in sys.argv:
        dense()
    else:
        algebra()
        extension_test()
        profile(3)
        assert profile(60)[2]==15314
