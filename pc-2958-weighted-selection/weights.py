"""Exact tests for weighted selection. Weight scales are common within each test."""
from check import *
from math import prod
from fractions import Fraction as F

def concave(a):
    return all(x*z<=y*y for x,y,z in zip(a,a[1:],a[2:]))

def ordered(a,b):
    j=sorted(set(a)&set(b))
    return all(a[x]*b[y]>=a[y]*b[x] for x,y in zip(j,j[1:]))

def profile(i):
    return max(-i-1,i-2,0)**2

def shifted(h,c):
    g=tuple(2-h[v] if v in c else h[v] for v in range(16))
    free=sorted(v for v in c if east[v] not in c)
    z=list(g)
    for v in c:z[v]=g[east[v]]-1
    for v in free:z[v]=-1
    return z

def exponents(f,loss):
    return sum(map(loss,f))

def bad_profile(i):
    return min(abs(i),abs(i-1))**2

def transfers():
    ties=improvements=counter=0
    for h in fields(4,{0}):
        for c in components(h,{0}):
            z=shifted(h,c)
            assert exponents(z,profile)==exponents(h,profile)
            # Reflection of any union of eligible negative components
            # can only reduce total cost. Use the maximal eligible union.
            flips=grow([v for v in c if z[v]<0 and adj[v]-c],
                       {v for v in c if z[v]<0})
            for v in flips:assert profile(-z[v])<=profile(z[v])
            r=[-t if i in flips else t for i,t in enumerate(z)]
            diff=exponents(h,profile)-exponents(r,profile)
            assert diff>=0
            ties+=diff==0
            improvements+=diff>0
            counter+=exponents(z,bad_profile)>exponents(h,bad_profile)
    assert counter and improvements
    print("maximal flip tests, equal/increased weights",ties,improvements)
    print("lost weights if only two central maxima",counter)

def example():
    A=[F(1,4),F(2,3),1,1,1,1,1,F(2,3),F(1,4)]
    r=[F(1,8),F(1,2),1,1,1,1,1,F(1,2),F(1,8)]
    assert concave(A) and concave(r)
    triples=[j+1 for j in range(1,8) if A[j]*(A[j-1]+A[j+1])==2
             and r[j]*r[j+1]==r[j]*r[j-1]==1]
    assert triples==[4,5,6]
    for d in [2,5,29,100,1000]:
        w=[x*y**(2*d) for x,y in zip(A,r)]
        assert concave(w)
        old=dict(zip(range(-4,5),w))
        new={j:old[j-(j>0)] for j in range(-4,6)}
        assert ordered(old,new)
        assert ordered({-i:y for i,y in new.items()},new)
        for j in range(9):
            for a,b in product([j-1,j+1],repeat=2):
                if min(a,b)<0 or max(a,b)>8:continue
                # Two legal neighbouring heights repeated d times each.
                boundary=(r[a]*r[b])**d
                assert A[j]*((r[a]*r[j])*(r[b]*r[j]))**d==boundary*w[j]
    print('maximizing centres',triples,'profile and edge reduction verified')
if __name__=='__main__':
    transfers()
    example()
