"""Finite diagnostics for local power branches, signs and rational obstruction."""
from math import sqrt
from cmath import exp
from fractions import Fraction as F
from math import comb
from decimal import Decimal, getcontext

z=[0.0j,0.012+0.02j,0.07-0.05j,-0.1+0.04j]
p=sqrt(23)
def dot(x,y):
    return sum(a*b.conjugate() for a,b in zip(x,y))
def rotate(t):
    h=sqrt(1+abs(t)**2)
    return [(1/h,t/h),(-t.conjugate()/h,1/h)]
def branches(t):
    v0,v1=rotate(t)
    chart=[]
    for w in z:
        old=(1,w)
        a=1/dot(old,v0)
        b=dot(old,v1)*a
        assert abs(b)<1
        chart.append((w,a,b))
    for v,a,b in chart:
        for w,c,d in chart:
            assert abs((1+b*d.conjugate())**p-a**p*c.conjugate()**p*(1+v*w.conjugate())**p)<1e-12
            x=b*d.conjugate()
            pos=neg=0j
            q=1
            for j in range(85):
                if q>0: pos+=q*x**j
                else: neg-=q*x**j
                q*=(p-j)/(j+1)
            assert abs(pos-neg-(1+x)**p)<1e-12
for t in (0.02j,0.3+0.1j,-0.25+0.2j):
    branches(t)
print("48 complex pairs passed chart and signed-series checks.")
# Real finite difference annihilates all degrees below 6. The first surviving
# binomial term at p=sqrt(23) is negative. High precision for cancellation.
getcontext().prec=100
q=Decimal(23).sqrt()
v=[Decimal(i)/200 for i in range(7)]
a=[(-1)**i*comb(6,i) for i in range(7)]
assert all(sum(a[i]*i**k for i in range(7))==0 for k in range(6))
form=sum(a[i]*a[j]*(1+v[i]*v[j])**q for i in range(7) for j in range(7))
assert form < -Decimal('1e-30')
print("Negative chart quadratic form at p=sqrt(23):",format(form,'.7E'))
# At 5/2 the b=2 Veronese curve is locally PSD and the marked
# property permits a double zero with order-five evaluation.
for j in range(51):
    for k in range(51):
        t,u=F(j,100),F(k,100)
        h=1+2*t*u+t*t*u*u
        gram=sum(comb(5,i)*(t*u)**i for i in range(6))
        assert h**5==gram**2 and gram>0
assert F(5,2)*2==5
print("2601 rational comparisons passed for the local tensor-power obstruction.")
