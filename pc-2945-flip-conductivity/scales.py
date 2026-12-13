"""Gaussian differentiation on finite rings independent of the stiffness shortcut."""
from fractions import Fraction as F
from functools import lru_cache

def run(n,rho):
    m2=1/rho+rho-2
    def C(i):
        i=i%n
        return (rho**i+rho**(n-i))/((1/rho-rho)*(1-rho**n))
    for i in range(n):
        assert (2+m2)*C(i)-C(i+1)-C(i-1)==int(i==0)
    # Stretch covariance and Gaussian moments
    D=[2*C(i)-C(i-1)-C(i+1) for i in range(n)]
    @lru_cache(None)
    def W(a):
        if not a: return F(1)
        return sum(D[(a[0]-a[i])%n]*W(a[1:i]+a[i+1:]) for i in range(1,len(a)))
    B=explicit=law=F(0)
    for i in [0,-1]:
        for j in [0,-1]:
            B+=W((i,j))/4
            explicit+=W((i,i,i,j))/2
            for k in range(n):
                t=(k,k,k,k)
                law-=(W((i,j)+t)-W((i,j))*W(t))/16
    # Independent stiffness derivative via C' = - C (-Delta_lat) C
    Cprime=lambda i:-sum(C(i-j)*D[j] for j in range(n))
    deriv=2*B+(Cprime(0)-Cprime(2))/2
    assert explicit+law==3*D[0]*deriv
    relative=(explicit+law)/B+W((0,)*4)/2
    d=2*rho/(1+rho)
    target=6*d-F(3,2)*d*d
    print('rho',rho,'N',n,'B',round(float(B),10),'first relative term',round(float(relative),10))
    if n==64:
        assert abs(B-rho/2)<F(1,10**15)
        assert abs(relative-target)<F(1,10**14)

for rho in [F(1,2),F(1,3)]:
    for n in (8,16,32,64):run(n,rho)
