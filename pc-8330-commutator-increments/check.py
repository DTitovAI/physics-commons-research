"""Exact finite examples for the increment criterion. Python 3, standard library, assertions enabled."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import defaultdict
from math import comb

assert __debug__

def extreme(freq):
    vals=set(freq)|{0}
    middle={u+v for u,v in combinations(vals,2)}
    return {u for u in vals if u and 2*u not in middle}

def inverse(H):
    n=len(H)
    T=[list(map(F,row))+[F(i==j) for j in range(n)] for i,row in enumerate(H)]
    for j in range(n):
        r=next(i for i in range(j,n) if T[i][j])
        T[j],T[r]=T[r],T[j]
        d=T[j][j]
        T[j]=[v/d for v in T[j]]
        for i in range(n):
            if j!=i:
                T[i]=[v-T[i][j]*w for v,w in zip(T[i],T[j])]
    return [row[n:] for row in T]

def mul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            r[i+j]+=x*y
    return r

def samples():
    # H has gap 1, A=B a Pauli with squared transverse component 1/4.
    # h=2 atan(1/8), cos h=63/65. Use an unknown constant offset.
    c=F(63,65)
    z=[F(1),c]
    for t in range(2,10):
        z.append(2*c*z[-1]-z[-2])
    vals=[F(17,23)+4*(1-((3+w)/4)**2) for w in z[1:]]
    y=[b-a for a,b in zip(vals,vals[1:])]
    assert len(y)==8 and min(y)>0
    H=[y[t:t+4] for t in range(4)]
    G=inverse(H)
    coef=[-sum(v*w for v,w in zip(row,y[4:])) for row in G]
    expected=mul([1,-2*c,1],[1,-2*(2*c*c-1),1])
    assert expected==coef+[1]
    # -2,-1,1,2 are the four recovered signed frequencies in units of the gap.
    assert extreme([-2,-1,1,2])=={-2,2}
    # Symmetric G: inverse row sum bounds the spectral norm.
    assert all(G[i][j]==G[j][i] for i in range(4) for j in range(4))
    low=1/max(sum(map(abs,r)) for r in G)
    eps=F(1,10**20)
    assert low>8*eps
    radius=(4*eps+8*eps*sum(map(abs,coef)))/(low-8*eps)
    rho=F(1,10**6)
    # The smallest center distance is 2 sin(h/2)>1/5. All arcs fit in (-pi,pi).
    assert 2-2*c>F(1,25)
    assert rho*(F(1,5)-rho)**3 > radius*2*(1+rho)**3
    # angular error < 2 rho, h>1/5, nonzero integer midpoint residual >=1
    assert 4*10*rho<1
    print("PASS: nine rising samples, offset removed, exact recurrence, disk and midpoint tests at sample error 1e-20")

def count(D):
    return 2*D*(D-1)+2*D*comb(D-1,2)+6*comb(D,4)

def four():
    # Diagonalize in a Householder basis. A=B=Z on the first spin.
    u=[1,2,3,4]
    E=[0,1,10,100]
    m=sum(x*x for x in u)
    V=[[m*int(i==j)-2*x*y for i,x in enumerate(u)] for j,y in enumerate(u)]
    A=[[sum(V[k][i]*V[k][j]*(1 if k<2 else -1) for k in range(4))
        for j in range(4)] for i in range(4)]
    assert all(sum(A[i][k]*A[k][j] for k in range(4))==m**4*int(i==j)
               for i,j in product(range(4),repeat=2))
    modes=defaultdict(int)
    for i,j,k,l in product(range(4),repeat=4):
        modes[E[i]-E[j]+E[k]-E[l]]+=A[i][j]*A[j][k]*A[k][l]*A[l][i]
    freq={f for f,v in modes.items() if v and f}
    assert len(freq)==count(4)==54
    double=extreme(freq)
    assert len(double)==12 and double=={2*(x-y) for x in E for y in E if x!=y}
    for f in list(freq):
        assert len(freq-{f,-f})<count(4)
    print("PASS: two spins, 54 nonconstant harmonics, 12 signed doubled gaps, missing pairs fail the count")

def spectator():
    # Local Pauli and H_probe fixed, vary spectator gap from 2 to 3.
    # At t=pi the isolated first spin with gap 2 has squared trace 4.
    def sff(g):
        return (sum((-1)**e for e in (0,2,g,2+g)))**2
    assert sff(2)==16 and sff(3)==0
    assert count(2)<count(4)
    # Collisions on an equally spaced spectrum: the support size is insufficient.
    E=range(4)
    freqs={i-j+k-l for i,j,k,l in product(E,repeat=4)}-{0}
    assert len(freqs)<count(4)
    print("PASS: spectator contrast 16 vs 0 and exact resonances force abstention")
samples()
four()
spectator()
