"""All interval comparisons use integers. Fractions also check small model examples."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from itertools import product

assert __debug__
N=2000
S=10**14
R=10**9
assert N%100==0

# Upper bound on ln 2 via atanh(1/3), including a geometric tail.
l2=sum(F(2,(2*i+1)*3**(2*i+1)) for i in range(10))
assert F(693147,10**6)<l2<l2+F(9,8)*F(2,21*3**21)<F(693148,10**6)

@lru_cache(None)
def score(j):
    """Upper bound for R times f((j/N)^2)^alpha, 1 <= j <= N."""
    assert 1<=j<=N
    t=S
    q=0
    for k in range(1,501):
        t=t*(N*N-j*j)//(N*N)
        q+=t//(2*k*(2*k-1))
        if not t:break
    h=S-q*10**6//693148
    # alpha_W > 34/25. Round the 34/25 power upwards.
    u=h**34*R**25
    v=S**34
    a,b=0,R
    while b-a>1:
        m=(a+b)//2
        if m**25*v>=u:b=m
        else:a=m
    assert b**25*v>=u
    return b

# Monotonicity of f(x)^alpha/x up to x=(31/50)^2.
# f'(x) >= (1/(2 ln 2)) sum_{k=0}^K (1-x)^k/(2k+1).
x=F(31,50)**2
fp=sum((1-x)**k/(2*k+1) for k in range(32))/(2*F(693148,10**6))
h=1-sum((1-x)**k/(2*k*(2*k-1)) for k in range(1,33))/F(693148,10**6)
assert F(34,25)*x*fp>h

@lru_cache(None)
def ratio(j):
    assert N//10<=j<=31*N//50
    return F(score(j)*N*N,R*j*j)

small=ratio(55*N//100)
assert small<F(986,1000)
bound=F(0)
count=0
# Round auxiliary concurrences upwards in units of 1/N.
for l in range(55*N//100,96*N//100):
    u=l+1
    d=3*N//25
    rad=3*l*(N-l)
    b=min(u,N+2*d-l,N//2+d-l+isqrt(rad)+1,31*N//50)
    b=max(N//10,b)
    z=min(b,(N+3*d-l+1)//2)
    assert N//10<=z<=b and l*l+b*b<=N*N
    # Charge the second entry its first b^2 units, the rest the third-entry rate.
    ceiling=F(score(u),R)+F(b*b,N*N)*ratio(b)+F(N*N-l*l-b*b,N*N)*ratio(z)
    assert ceiling<F(986,1000),(l,ceiling)
    bound=max(bound,ceiling)
    count+=1
# c >= .96 forces .62-c+sqrt(3c(1-c)) < 0.
assert F(3)*F(96,100)*F(4,100)<F(34,100)**2
assert 2*F(693148,10**6)/100<F(3,25)**2
assert F(11,8)/100<F(14,1000)
def upper(x):return (x.numerator*10**6+x.denominator-1)//x.denominator
print('Row score upper ceilings, millionths:',upper(small),upper(bound))
print('Grid intervals:',count,'; local Bloch radius cap 3/25; score threshold 493/500')

# Check the two-bit probabilities, all three pairings, and the parity model.
p=[F(k,10) for k in (4,3,2,1)]
assert sum(p)==1
for j in (1,2,3):
    k,l=[i for i in (1,2,3) if i!=j]
    assert p[0]*p[j]!=p[k]*p[l]
for x,y in product(range(2),repeat=2):
    t=p[2*x]+p[2*x+1]
    assert t*p[2*x+y]/t==p[2*x+y]
# Open-set test: 3-bit even parity, mix uniform 1/4, so masses are 7/32 and 1/32.
probs={x:F(7 if sum(x)%2==0 else 1,32) for x in product(range(2),repeat=3)}
assert sum(probs.values())==1
for i in range(3):
    for x in probs:
        y=list(x);y[i]^=1
        assert probs[x]+probs[tuple(y)]==F(1,4)
assert 8**8 < 2**6*7**7  # h(1/8) < 3/4
print('Classical conditioning checks passed')
