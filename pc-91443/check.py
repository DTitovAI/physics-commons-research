"""Finite arithmetic checks for the analytic argument. Standard Python 3.9+."""
from itertools import combinations
from math import isqrt,pi
from cmath import exp
from collections import Counter

def primes(bound):
    return [n for n in range(5,bound+1,4) if all(n%i for i in range(2,isqrt(n)+1))]

def check():
    # Exact character permutations and divisibility, both signs included.
    ps=primes(400)
    ops=0
    for p in ps:
        squares={r*r%p for r in range(1,p)}
        assert p-1 in squares and len(squares)*2==p-1
        chi=[0]+[1 if i in squares else -1 for i in range(1,p)]
        assert sum(chi)==0
        for k in {eps*r*r%p for eps in (-1,1) for r in range(p)}:
            if k: assert [chi[j*k%p] for j in range(p)]==chi
            else: assert chi[k]==0
            ops+=1
        for a in range(p):
            assert sum(chi[j]*chi[(j+a)%p] for j in range(p))==(p-1 if a==0 else -1)
    print("primes, signed square residue cases",len(ps),ops)
    # Finite version of the root and collision estimates.
    aliases=0
    for L in [1,2,4,8,16,32,64,128,256,512]:
        for P in [4,8,16,32,64,128]:
            group=[p for p in ps if P<=p<=2*P]
            for a in range(-60,61):
                hh=[sum(k!=0 and k%p==0 for p in group)
                    for k in (n*n+a for n in range(L,2*L))]
                assert sum(hh)<=2*len(group)*((L+P-1)//P)
                assert sum(x*x for x in hh)<=max(hh)*sum(hh)
                aliases+=1
    print("alias blocks",aliases)
    exc=0
    for a in range(-96,97):
        A,B=Counter(),Counter()
        for m in range(2,161):
            for n in range(1,m):
                b=m*m-n*n-a
                if b<=0 or isqrt(b)**2!=b:continue
                k=isqrt(b)
                assert k*k+a!=0
                if n*n+a==0:
                    assert k==m
                    exc+=1
                    continue
                A[n]+=1
                B[k]+=1
        for table in [A,B]:
            for r,c in table.items():
                d=abs(r*r+a)
                assert d and c<=sum(d%i==0 for i in range(1,isqrt(d)+1))
    print("exceptional diagonal triples",exc)
    # Direct floating-point reconstruction, independent of the masks above.
    pts=[exp(2j*pi*j/5) for j in range(5)]
    triples=list(combinations(range(5),3))
    assert all(len({pts[i] for i in t})==3 for t in triples)
    err=0.0
    for n in range(1,81):
        for sign in [-1,1]:
            k=n*n*sign
            assert k%5 in [0,1,4]
            y=[z**(1+k%5) for z in pts]
            for t in triples:
                for i,z in enumerate(pts):
                    out=0j
                    for j in t:
                        v=y[j]
                        for a in t:
                            if a!=j:v*=(z-pts[a])/(pts[j]-pts[a])
                        out+=v
                    err=max(err,abs(out-y[i]))
    assert err<1e-12
    print("five-point interpolation triples",len(triples),"error below 1e-12")
    print("PASS (finite diagnostics only)")
if __name__=='__main__':
    if not __debug__:raise SystemExit("Please enable assertions")
    check()
