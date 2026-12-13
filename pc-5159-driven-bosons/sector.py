"""Exact tests in 3-site canonical Fock space. Unnormalized monomial basis."""
from fractions import Fraction as F
from math import factorial,prod
from collections import defaultdict

def scale(a,c):
    return {k:v*c for k,v in a.items() if v*c}

def add(a,b):
    r=defaultdict(F,a)
    for k,v in b.items():
        r[k]+=v
    return {k:v for k,v in r.items() if v}

def times(a,b):
    r=defaultdict(F)
    right=defaultdict(list)
    for (k,j),v in b.items():
        right[k].append((j,v))
    for (i,k),v in a.items():
        for j,w in right[k]:
            r[i,j]+=v*w
    return {k:v for k,v in r.items() if v}

def com(a,b):
    return add(times(a,b),scale(times(b,a),-1))

def run(N,R):
    U=F(3,2)
    omega=32*(1+U)*R
    coeff={0:F(7,8),1:F(-1,3),-1:F(-1,3)}
    states=[(x,y,N-x-y) for x in range(N+1) for y in range(N+1-x)]
    def h(n):
        return min(1,max(0,2-F(n,R)))
    def metric(s):
        return prod(factorial(n) for n in s)
    def diag(f):
        return {(x,x):sum(f(u) for u in x) for x in states}
    K={}
    hops={}
    D=diag(lambda n:U*n*(n-1)/2)
    for v in states:
        for i,j in [(0,1),(1,0),(1,2),(2,1)]:
            x,y=v[i],v[j]-1
            if y<0:
                continue
            w=list(v)
            w[i]+=1
            w[j]-=1
            w=tuple(w)
            amp=(y+1)*h(y+1)*h(x+1)
            if amp:
                K[w,v]=amp
                hops[w,v]=(x,y)
                assert D[w,w]-D[v,v]==U*(x-y)
    tests=0
    for p in (3,4,7):
        s=2*p**3
        def f(n):
            return (s+n)**p
        def g(n):
            return f(n+1)-f(n)
        M=diag(f)
        C={}
        for ell,jell in coeff.items():
            C[ell]={}
            for key,(x,y) in hops.items():
                u=U*(x-y)
                deriv=F(p*((s+x+1)**(p-1)-(s+x)**(p-1)),U) if u==0 else (g(x)-g(y))/u
                C[ell][key]=-K[key]*deriv*jell*(u/(u+ell*omega) if ell else 1)
        for ell,jell in coeff.items():
            for (w,v),a in C[ell].items():
                assert metric(w)*a==metric(v)*C[-ell][v,w]
        # Check the full Fourier coefficients of the operator equation (3).
        H={n:scale(K,-v) for n,v in coeff.items()}
        H[0]=add(H[0],D)
        G=C.copy()
        G[0]=add(G[0],M)
        for k in range(-2,3):
            lhs=scale(G.get(k,{}),omega*k)
            rhs={}
            for n,v in coeff.items():
                if k-n in G:
                    lhs=add(lhs,com(H[n],G[k-n]))
                    rhs=add(rhs,scale(com(K,C[k-n]),-v))
            assert rhs and lhs==rhs
            tests+=1
    print('N',N,'R',R,'states',len(states),'hops',len(K),'nonzero matrix identities',tests)
    return tests

if __name__=='__main__':
    assert __debug__
    print('Total',sum(run(n,4) for n in (4,8,10,13)))
