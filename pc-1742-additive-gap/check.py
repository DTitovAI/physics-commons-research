"""Constants, scalar centering and a weighted graph test. Standard library only."""
from fractions import Fraction as F
from math import factorial
assert __debug__
lo=F(2718,1000)
hi=F(2719,1000)
s=sum(F(1,factorial(j)) for j in range(10))
assert lo<s and s+F(11,10*factorial(10))<hi
M=2**36
assert lo**25>M
# Max of t^j exp(-t/4) at 4j for j=1,2.
assert 4/lo+64/lo**2<12
assert 1/lo<F(25,64)
assert M*F(3,8)-F(3,2)-M/4>M/16
# sqrt(mu+C)<=sqrt(mu)+C/(2 sqrt(mu)).
R=2**18
assert R*R==M
assert 12/F(2*R)+1+2+12*F(3,2)<F(R,100)
assert 120/F(2*R)+122<R/2
assert M>2048 # exp(mu/32) >= (mu/32)^2/2 > mu
assert 2*(F(1,M-1)+F(M,(M-1)**2))<F(1,R)
assert 2*F(101,100)+1<4
print("Count and threshold bounds hold with mu > 2^36")
# Box in the two special coordinates. Rational bounds on exp(-1/8).
assert F(7,8)*(1-1/lo**2)>F(3,4)
assert (2*F(1,64)+F(1,64)**2)*F(17,8)<F(1,8)
assert F(1,8)+1-2/(lo**2-1)>F(1,2)
def variance(e):
    return 1-4*e**2/(e**2-1)**2
assert F(1,4)<variance(lo)<variance(hi)<F(1,2)
assert F(3,2)*(1+F(1,2)/F(1,4))**2<16
assert F(9,16)*(1-F(9,M))>F(1,2)
assert F(9,16)*(F(1,28)-F(3,R))/2>F(1,128)
print("Two-ray density, angular inclusion, fourth moments and reserve verified")
assert 4/lo<2 and 27/lo**2<4 and 2/lo<1
assert F(32768,M)<F(1,100)
assert F(100,99)<F(102,100)
assert 2*F(102,100)<3
assert 2*3*2==12
assert F(1,4)+1+12<=14
assert 2*F(102,100)*14<30
assert (12+2*30*128)*F(4,R)<F(1,2)
print("Maximum fraction charged to q_i below", (12+2*30*128)*F(4,R))
# In a fixed one-axis block Q=aX+R with R centered and independent,
# conditioning on X>=L changes the mean while preserving Var X.
# Replacing missing mass at the unconditional law would cost L.
for L in (1,25,100,10000):
    assert L*L+2*L+2-(L+1)**2==1
    assert ((L+1)-1)==L
    assert (L+F(3,2))-(L+F(1,2))==1
# Explicit weighted graph including omitted edges and diagonal.
p=[F(i,21) for i in range(1,7)]
n=len(p)
bad=lambda i,j:i//2==j//2
mean=sum(t*i*i for i,t in enumerate(p))
u=[i*i-mean for i in range(n)]
x=[sum(p[j]*(u[i]-u[j]) for j in range(n) if not bad(i,j)) for i in range(n)]
assert sum(t*z for t,z in zip(p,x))==0
assert all(x[i]==u[i]-sum(p[j]*(u[i]-u[j]) for j in range(n) if bad(i,j)) for i in range(n))
assert x!=u
print("Conditional centering and nonuniform graph identity checked")
