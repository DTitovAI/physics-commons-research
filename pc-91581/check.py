"""Exact independent enumeration and a large Fourier test. Python 3.9+, no packages."""
from itertools import product,combinations
from fractions import Fraction as F
from collections import defaultdict
def plus(x,y):
    return tuple(a^b for a,b in zip(x,y))
def sign(a,b):
    return -1 if a and b and a!=b else 1
def sym(x,y):
    return prod(sign(a,b) for a,b in zip(x,y))
def prod(values):
    z=1
    for v in values:z*=v
    return z
def span(gens):
    G=[(0,)*len(gens[0])]
    for g in gens:
        assert g not in G and all(sym(a,g)==1 for a in G)
        G+= [plus(a,g) for a in G]
    return G
def ops(p):
    return [[2*sum(sign(t,e)*p[e]*p[e^a] for e in range(4)) for a in range(4)] for t in range(4)]
def verify(gens,laws,enumerate_errors=True):
    S=span(gens)
    r,m=len(gens),len(laws)
    assert r<m
    chars=list(product((1,-1),repeat=r))
    L=[[sum(sign(t,e)*p[e] for e in range(4)) for t in range(4)] for p in laws]
    W=[ops(p) for p in laws]
    A=[prod(L[i][t[i]] for i in range(m)) for t in S]
    N=[sum(prod(W[i][t[i]][a[i]] for i in range(m)) for a in S) for t in S]
    def fw(a,s):
        return sum(v*prod(s[i] for i in range(r) if (j>>i)&1) for j,v in enumerate(a))
    if all(sum(a*a for a in p)==F(1,2) for p in laws):
        assert N[0]==sum(a*a for a in A)
        def b(i,t):
            if not t:return 1
            x=L[i][t]
            y,z=[L[i][g] for g in range(1,4) if g!=t]
            assert min(x,y,z)>=0
            return F(1,2) if not x else 1/(1+min(F(1),y*z/x))
        for i in range(m):
            assert sum(b(i,t) for t in range(1,4))<=F(85,42)
        B=0
        for j,t in enumerate(S[1:],1):
            weight=prod(b(i,g) for i,g in enumerate(t))
            assert N[j]*weight>=A[j]
            B+=weight
        if m==78:assert B<=F(1,2)
    P=defaultdict(lambda:defaultdict(int))
    if enumerate_errors:
        for e in product(range(4),repeat=m):
            s=tuple(sym(e,t) for t in gens)
            P[s][min(plus(e,a) for a in S)]+=prod(p[g] for p,g in zip(laws,e))
    R=0
    for s in chars:
        q,n=fw(A,s),fw(N,s)
        if enumerate_errors:
            assert q==2**r*sum(P[s].values())
            assert n==2**(m+r)*sum(x*x for x in P[s].values())
        assert q>=0 and n>=0
        if not q:assert not n
        else:R+=F(n,q)/2**r
    assert R<=1
    return R
def law(a,b,c,d):
    return tuple(F(v,a+b+c+d) for v in (a,b,c,d))
def main():
    if not __debug__: raise RuntimeError('enable assertions')
    p=law(4,1,0,1)
    laws=[p,law(4,1,1,0),law(1,1,0,0),law(1,1,1,1),law(5,2,1,1)]
    assert sum(i*i for i in p)==F(1,2)
    count=zero=0
    vectors=list(product(range(4),repeat=3))[1:]
    spaces=set()
    for x,y in combinations(vectors,2):
        if sym(x,y)<0:continue
        key=tuple(sorted((x,y,plus(x,y))))
        if key in spaces:continue
        spaces.add(key)
        for h in ([p]*3,[laws[2]]*3,[p,laws[1],laws[2]],[laws[4],laws[0],laws[3]]):
            v=verify([x,y],h)
            count+=1
            zero+=int(v==1)
    assert len(spaces)==315
    print('rank-2 spaces on 3 sites',len(spaces),'tests',count,'equalities',zero)
    higher=[(1,2,2,1,0),(0,1,2,2,1),(1,0,1,2,2),(2,1,0,1,2)]
    for d in (3,4):
        for h in ([p]*5,[laws[0],laws[1],laws[2],laws[0],laws[1]],laws):
            verify(higher[:d],h)
    print('six rank-3/4 tests on five sites passed')
    gs=[(1,2,3)*26,(2,3,1)*26]
    b=min(sum(c not in (0,a) for c in t) for t in span(gs)[1:] for a in (1,2,3))
    assert b==52 and 2**2*F(5,6)**b<F(1,2048)
    R=verify(gs,[p]*78,False)
    assert 0<R<1
    print('rank-2 mixed test m=78 b=52, 0<R<1, exact deficit in (10^-n,10^(-n+1)]')
    n=1
    while 1-R<=F(1,10**n):n+=1
    print('n =',n)
    assert F(168,127)**5>4
    print('rate cutoff > 2/5 verified')
if __name__=='__main__':main()
