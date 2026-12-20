"""Exact tests of the variational and telescoping formulas. Python 3.9+."""
from fractions import Fraction as Q
from math import comb
from random import Random

# Take f(p)=p^2/2, subinterval [0.3,0.7]. Its conjugate has the same formula.
def f(p):
    return p*p/2

def H(n):
    return sum(Q(1,j) for j in range(1,n+1))

count=0
for n in range(1,22):
    for k in range(n+1):
        expected=Q(0)
        for r in range(1,n+1):
            mean=Q(0)
            for m in range(max(0,r-(n-k)),min(r,k)+1):
                prob=Q(comb(k,m)*comb(n-k,r-m),comb(n,r))
                mean+=prob*Q(m,r)
                expected+=prob*f(Q(m,r))
            assert mean==Q(k,n)
        assert 0<=expected-n*f(Q(k,n))<=H(n)/8
        count+=1
print("hypergeometric bridges checked:",count)

# The mesh is scaled to unit size for the finite Bellman comparison.
# U0 is linear on each unit interval, with both increasing and decreasing slopes.
rng=Random(1661)
count=0
for trial in range(6):
    slopes=[Q(rng.randrange(3,8),10) for _ in range(29)]
    U=[Q(0)]
    for w in slopes:
        U.append(U[-1]+w)
    dyn=U[:]
    for n in range(1,10):
        dyn=[dyn[i]-f(dyn[i]-dyn[i-1]) for i in range(1,len(dyn))]
        for i,V in enumerate(dyn,n):
            # Continuous minimum over all feet and minimum with integer feet.
            exact=min(U[j]+slopes[j]*(y-j)+Q((i-y)**2,2*n)
                      for j in range(i-n,i)
                      for y in [min(j+1,max(j,i-n*slopes[j]))])
            rounded=min(U[i-j]+Q(j*j,2*n) for j in range(n+1))
            assert exact<=rounded<=exact+2
            assert exact-H(n)/2<=V<=rounded+H(n)/8
            count+=1
print("quadratic primitive comparisons:",count)

# Independent arrays, no PDE assumptions. Compute the error directly and also
# transport the remainders after subtracting the exact difference in (11).
def P(w):
    return [(1-a)*x+a*w[i-1] for i,x in enumerate(w)]

def diff(w):
    return [w[i-1]-x for i,x in enumerate(w)]

def mul(u,v):
    return [x*y for x,y in zip(u,v)]

def add(u,v):
    return [x+y for x,y in zip(u,v)]

def arr():
    return [Q(rng.randrange(-8,9),9) for i in range(19)]

h=Q(1,13)
for a in (Q(1,5),Q(4,5)):
    D=direct=remainder=[Q(0)]*19
    A=arr()
    for j in range(48):
        A1=arr()
        D1=arr()
        rho,sigma=arr(),arr()
        wp=P(D)
        forcing=[A[i]*((D1[i]-wp[i])/h-rho[i])-sigma[i] for i in range(19)]
        R=[-A[i]*rho[i]-sigma[i]+((A[i]-A1[i])*D1[i]+
           a*(A[i-1]-A[i])*D[i-1])/h for i in range(19)]
        direct=add(P(direct),diff(forcing))
        remainder=add(P(remainder),diff(R))
        assert direct==add(remainder,[x/h for x in diff(mul(A1,D1))])
        D,A=D1,A1
    for j in range(75):
        kernel=[comb(j,r)*a**r*(1-a)**(j-r) for r in range(j+1)]
        assert sum(abs(x-y) for x,y in zip(kernel+[0],[0]+kernel))==2*max(kernel)
print("telescoping: two orderings x 48 steps with 19 sites")
print("binomial absolute differences: 150 exact kernels")
print("Finite checks only. No registered checker verdict.")
