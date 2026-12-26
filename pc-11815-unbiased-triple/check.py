"""Exact consistency checks, supplementary to the all-primes proof."""
from math import factorial
from itertools import product
assert __debug__

def interp(values,p):
    # Interpolation on F_p, using sums against powers at the nonzero nodes.
    assert len(values)==p
    return [values[0]%p]+[
        -sum(v*pow(j,p-1-l,p) for j,v in enumerate(values))%p
        for l in range(1,p)]

def matrix_test(p,sign):
    m=p-1
    # W[k][j]=binomial(sign*k*j,n). Compare every output coefficient.
    W=[[1]*p for _ in range(p)]
    powers=[[pow(j,d,p) for j in range(p)] for d in range(p)]
    L=[[0]*p for _ in range(p)]
    for n in range(p):
        if n:
            u=pow(n,-1,p)
            W=[[W[k][j]*(sign*k*j-n+1)*u%p for j in range(p)] for k in range(p)]
        for a in range(p):
            vals=[sum(i*j for i,j in zip(row,powers[a]))%p for row in W]
            coeff=interp(vals,p)
            for l,c in enumerate(coeff):
                weight=2*n-l+a-m
                if l>n: assert c==0
                else: assert weight>=-m
                if weight<0: assert c==0
                if weight==0: L[l][a]=(L[l][a]+c)%p
    for l,a in product(range(p),repeat=2):
        assert L[l][a]==(-sign**l*pow(factorial(l),-1,p)%p if l+a==m else 0)

def seed_test(p):
    m=p-1
    ch=[pow(j,m//2,p) for j in range(p)]
    ch=[-1 if x==m else x for x in ch]
    assert ch[0]==0 and sum(ch)==0
    # Gauss sum squared, in the ordinary cyclic group ring before evaluation.
    square=[sum(ch[j]*ch[(t-j)%p] for j in range(p)) for t in range(p)]
    assert square==[1-p]+[1]*m
    # Fourier seed at every frequency as a polynomial in zeta.
    for k in range(1,p):
        c=[ch[(pow(k,-1,p)*i)%p] for i in range(p)]
        assert c==[ch[k]*x for x in ch]
    for sign in [-1,1]:
        v=[sign*x-int(j==0) for j,x in enumerate(ch)]
        coeff=interp(v,p)
        target=[0]*p
        target[0],target[m//2],target[m]=p-1,sign%p,1
        assert coeff==target
        for e in [1,-1]:
            # No repeated root except at the excluded prime.
            repeats=[a for a in range(p) if (a*a-e*a+1)%p==0 and (2*a-e)%p==0]
            assert len(repeats)==int(p==3)
    # The two upper bounds cannot hold for any orders <= corresponding degrees.
    assert all(a+b<p or (m-a)+(m-b)<p for a,b in product(range(p),repeat=2))

def exception():
    # p=3. The Fourier seed relative to its value at 0 has exponents [0,1,0].
    # Both x and D*x must have flat unnormalized Fourier sums.
    for y in ([0,2,2],[0,0,2]):
        for k in range(3):
            a=[(y[j]+j*k)%3 for j in range(3)]
            assert sorted(a.count(t) for t in range(3))==[0,1,2]

for p in (3,7,11,19,23,31,43,47,59,67,71,79,83,103):
    assert p%4==3 and all(p%i for i in range(2,p))
    seed_test(p)
    if p<=31:
        for sign in (1,-1): matrix_test(p,sign)
exception()
print('Fourier matrix reductions, both signs: 3 7 11 19 23 31')
print('Character, Gauss and discriminant checks: 14 primes through 103')
print('The excluded p=3 has a compatible vector in the phase equations.')
print('All exact checks passed. The general argument is in proof.md.')
