"""Finite algebra and quadrature checks only. Python 3 standard library."""
from fractions import Fraction as R
from math import exp, factorial, log1p, pi

def radial(l,n):
    return 2*n*(2*l+2*n+1)
def kcoef(l,n):
    return R(1,2*l+2*n+3)
def ek(l,n,j):
    v=R(1,factorial(j)*2**j)
    for i in range(j):
        v*=kcoef(l,n+i)
    return v
count=0
for l in (0,1,2,3,6,12,25,80,250,1000):
    for n in range(16):
        for j in range(1,13):
            x=ek(l,n,j)*radial(l,n+j)-ek(l,n,j-1)
            y=ek(l,n-1,j)*radial(l,n) if n else R()
            assert x==y
            count+=1
print("radial exponential intertwining coefficients",count)

# In s, apply b^(l+1/2) d_t^(2l) b^(l-1/2) to exp(lambda*s).
# At each d_t the exponent of b drops by one. x'=b, b'/b=-x.
count=0
for l in list(range(16))+[22,36]:
    for lam in map(R, ("0","1/2","1/3","-7","17/5","99")):
        v=[R(1)]
        expected=R(1)
        for i in range(2*l):
            u=[R()]*(len(v)+1)
            alpha=R(2*l-1,2)-i
            for j,c in enumerate(v):
                if j:
                    u[j-1]+=R(j,2)*c
                u[j]+=lam*c
                u[j+1]-=(R(j,2)+alpha)*c
            v=u
            expected*=lam+alpha
        assert v[0]==expected and not any(v[1:])
        count+=1
print("half-density identities",count)

# Independent direct quadrature in L, including k of both signs.
def q(k):
    return k/(1-exp(-2*pi*k)) if k else 1/(2*pi)
def exact(k,T):
    if k==0:
        return 1/(1+exp(2*pi*T))
    return (log1p(exp(-2*pi*(T+k)))-log1p(exp(-2*pi*T)))/(-2*pi*k)
def integrate(k,T):
    def f(L):
        r=exp(-2*pi*L)
        return r/((1+r)*(q(k)+r*q(-k)))
    n=16000
    h=(max(T,abs(k))+9-T)/n
    return h*sum((1 if j in (0,n) else 2 if j%2==0 else 4)*f(T+j*h)
                 for j in range(n+1))/3
count=0
for k in (-24,-5,-0.25,0,0.25,5,24):
    assert abs(exact(k,0)+exact(-k,0)-1)<1e-12
    for T in (0,0.25,1,6,16):
        assert abs(exact(k,T)-integrate(k,T))<1e-9
        count+=1
print("integrated inverse checks within 1e-9",count)
print("PASS")

