"""Finite exact consistency checks. All inequalities and products use rational arithmetic."""
from fractions import Fraction as Q
from math import comb

assert __debug__
EL, ER = Q(32, 5), Q(1, 10)
def F(x):
    return (2+x)/3

assert EL/ER == 64 and F(EL)/F(ER) == 4
print("exp(L-R) = 64, exp(f(L)-f(R)) = 4, shock speed = 1/3")
# u and v represented by exponentials of cell states. The update read directly
# from the conservation law becomes multiplicative. Compare with independent
# binomial evaluation of w, including the d=j-n shift in the second component.
def E(j):
    return max(EL**(-j), ER**(-j))
def W(n,j):
    return sum(comb(n,k)*2**(n-k)*E(j-k) for k in range(n+1))/3**n
def profile(n,j):
    return W(n,j-1)/W(n,j)

row=range(-9,24)
u={j: (EL if j<=0 else ER) for j in row}
v={j:Q(1) for j in row}
rays={}
count=0
for n in range(17):
    for j in row:
        assert u[j] == profile(n,j)
        assert v[j] == rays.get(j-n,Q(1))
        # The min-of-modes error is bounded by their geometric mean.
        e=EL**(-j)*F(EL)**n
        a=ER**(-j)*F(ER)**n
        assert max(e,a)<=W(n,j)<=e+a
        assert (e+a-W(n,j))**2 <= (EL*ER)**(-j)*((2+Q(4,5))/3)**(2*n)
        count+=1
    for d in range(-30,24):
        rays[d]=rays.get(d,Q(1))*profile(n,n+d)/profile(n,n+d+1)
    v={j:v.get(j-1,Q(1))*u.get(j-1,EL)/u[j] for j in row}
    u={j:u[j]*F(u.get(j-1,EL))/F(u[j]) for j in row}
print("cell pairs including all boundary and mode tests:",count)

# e^K at positions m/3, with P's affine part canceled.
def ratio(m):
    y=Q(4)**(-m)
    return (1+64*y)*(1+y/64)/(1+y)**2

for m in range(-36,37):
    assert ratio(-m)==ratio(m)>1
for n in range(25):
    for j in range(-12,17):
        def Wbar(i):
            return EL**(-i)*F(EL)**n+ER**(-i)*F(ER)**n
        assert Wbar(j-1)*Wbar(j+1)/Wbar(j)**2 == ratio(3*j-n)
print("exact centered second differences: 725")

# A = (1/2) sum_m (-1)^m K(m/3). Combine the logarithms before
# bounding. Since log(1+t)<=t, K(m/3) <= 64 * 4^(-|m|).
N=30
p=Q(1)
for i in range(-N,N+1):
    p*=ratio(i)**((-1)**(i%2))
z=(p-1)/(p+1)
assert 0<z<Q(1,10)
# atanh(z)=log(p)/2
T=9
lo=sum(z**(2*k+1)/(2*k+1) for k in range(T))
tail=Q(64,3*4**N)
hi=lo+z**(2*T+1)/((2*T+1)*(1-z*z))+tail
lo-=tail
scale=10**15
a=int(lo*scale)
b=int(hi*scale)+1
assert a>0 and b-a<=2
print("certified A(log(64)) in [%d, %d] / 10^15" % (a,b))
print("all finite rational tests passed")
