"""Exact checks of the strip identity and endpoint sums on finite models."""
from fractions import Fraction as F
from itertools import product
import json

def mul(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def mv(A,v):
    return [sum(x*y for x,y in zip(r,v)) for r in A]
def norm(v):
    return sum(a*a for a in v)
def strips(N,w):
    # K is block-circulant. A visible row bit and a hidden center label.
    inds=list(product(range(2),range(N)))
    K=[[F((2+i)*(2+j)+int(i==j))*(1+w*int(q==p)) for j,p in inds]
       for i,q in inds]
    a=[F(1+i) for i,q in inds]
    u=mv(K,a)
    z=norm(u)
    Z=sum(norm(row) for row in K)
    rho=[x*x/z for x in u]
    H=[[x/ui for x in row] for row,ui in zip(K,u)]
    # F here is scaled by 1/sqrt(z). Restore the factor in the variance.
    def avg(ix):
        return [sum(rho[i]*H[i][j] for i in ix)/sum(rho[i] for i in ix)
                for j in range(2*N)]
    ix=range(2*N)
    unconditional=avg(ix)
    means=[avg(range(k*N,(k+1)*N)) for k in (0,1)]
    def dist(xs,ys):
        return norm([x-y for x,y in zip(xs,ys)])
    before=sum(rho[i]*dist(means[i//N],unconditional) for i in ix)
    last=sum(rho[i]*dist(H[i],means[i//N]) for i in ix)
    neutral=sum(sum(row[k*N:(k+1)*N])**2/N for row in K for k in (0,1))
    assert (before+last)*z/Z==1-norm(mv(K,u))/(z*Z)
    assert last*z/Z>=1-neutral/Z
    if w>0:
        assert neutral<Z
    return last*z/Z==1-neutral/Z

def blocks(N,s):
    # Diagonal positive transfer in a two-state basis per charge.
    # f is a cyclic shift times a fixed, nontrivial normal matrix.
    M=[[F(3,5),F(1,5)],[F(1,5),F(2,5)]]
    R=[[F(1,1+q+i) for i in (0,1)] for q in range(N)]
    Z=sum(x**s for row in R for x in row)
    X=[sum(r[i]**s*norm(M[i]) for i in (0,1))/Z for r in R]
    h=s//2
    for q in range(N):
        p=(q+1)%N
        def C(k):
            return sum(R[q][i]**(s-k)*R[p][j]**k*M[j][i]**2
                       for i,j in product(range(2),repeat=2))/Z
        assert C(0)==X[q] and C(s)==X[p]
        assert C(h)**s<=X[q]**(s-h)*X[p]**h

eq=0
for N in (2,3):
    assert F(N-1,N**3)>F(1,26)
    for w in (0,1,3,9):
        eq+=strips(N,w)
    for s in range(3,20):
        blocks(N,s)
print(json.dumps(dict(cut_cases=8,cut_equalities=eq,charge_cases=34),sort_keys=True))
