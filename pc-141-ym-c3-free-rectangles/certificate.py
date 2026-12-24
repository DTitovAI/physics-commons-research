"""Exact rational checks for induction and for signs of the trace recursion."""
from fractions import Fraction as F
import json
def inc(x,m):
    return ((1+x)*(1+x*x))**m-1
x=F(1,100)
z=x
for _ in range(3):
    z=inc(z,2)
assert z*z<80*x*x and 3*z*z<1
a=F(4,5)**16
assert a<F(1,32)
assert inc(a/80,4)<5*a/80
assert a*a/80<=16*a/1024
assert 8*6+6*5<=80
assert 2*(F(64,1024)+F(1,16))**4<=F(1,1024)
# Ratio tests for u^2 a^(2u), u a^(2u); log(2)>1/2.
assert 4*a*a<1 and 96*a*a/80<F(1,2)
assert 2*4*a*a/80*(1+4*a*a/80)<F(1,4)
for u in range(1,33):
    h=a**(2*u)/80
    for t in [h,4*u*h]:
        assert inc(t,2*u)<=4*u*t
n=0
for i in range(13):
    for j in range(13):
        r1,r2=F(i,40),F(j,40)
        for c in (0,1,2,9):
            def tails(p):
                return r1**p+r2**p, c*r1**p+2*r2**p
            def err(p):
                r,b=tails(p)
                return (1+r)*(1+b)/(1+tails(2*p)[1])-1
            for t in [1,2,4]:
                e=err(t)
                if 3*e*e<=1:
                    assert max(tails(t))<=e and err(2*t)<=e*e
                    n+=1
print(json.dumps(dict(square_constant_ceiling=80,
   triple_enlargement_at_one_percent_scaled_floor=int(10**9*z),
   tested_spectral_profiles=n,exact=True)))
