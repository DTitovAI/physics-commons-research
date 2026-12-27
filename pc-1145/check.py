"""Exact finite checks for the constants in proof.md and window.md."""
from fractions import Fraction as F
from math import factorial
assert __debug__

def ev(poly, gaussian=True):
    total=F(0)
    for i,c in enumerate(poly):
        if i%2:
            continue
        t=factorial(i)//(2**(i//2)*factorial(i//2)) if gaussian else F(2,i+1)
        total+=t*c
    return total

def mul(p,q):
    result=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            result[i+j]+=x*y
    return result

# Gaussian projections, including normalization of the constant mode
hpolys=[[1],[0,1],[-1,0,1],[0,-3,0,1]]
for i,p in enumerate(hpolys):
    for j,q in enumerate(hpolys):
        assert ev(mul(p,q))==(factorial(i) if i==j else 0)
        if j>=i:
            for n in range(j,16):
                assert ev(mul(q,[0]*n+[1]))==ev([0]*(n-j)+[factorial(n)//factorial(n-j)])
assert [F(2**(i-1),factorial(i)) for i in (1,2,3)]==[1,1,F(2,3)]
gain=1+F(1,6)+F(2,3)*(2*F(1,6))**2
assert gain==F(67,54)
# K = right hand coefficient of X. Bound on sqrt(D) in multiples of e.
bound=lambda K,g:6*K/g
assert bound(3,F(1))==18 and bound(2,F(1))==12
assert bound(2,gain)==F(648,67)
assert bound(F(1,2)+2,gain)==F(162*5,67)
# An enclosure from the exponential series and a geometric tail
lo=sum((F(1,factorial(i)) for i in range(17)),F(0))
hi=lo+F(1,factorial(17))*F(18,17)
for c in (18,12,F(648,67)):
    left,right=(c*lo)**2,(c*hi)**2
    print("coefficient of e =",c,"squared bound in millionths:",int(10**6*left),int(10**6*right)+1)
assert F(691177146,10**6)<left<right<F(691177147,10**6)<692
# At a sine profile w=cos(x) exp(-s), A=4 exp(-3s)/(3 pi).
# B=A/2, C=A. At s=1/3 the gain from retaining 3 modes is exact
# for the projection estimate, while the Hermite tail stays nonnegative.
assert F(1,3)*F(1,2)==F(1,6) and F(1,3)**2==F(1,9)
# Compact averaging kernel, in the unit variable
assert ev([F(15,16),0,F(-30,16),0,F(15,16)],False)==1
assert ev([0,0,15],False)==10
assert F(15,8)<2 and 100 < 6**2*3
h=F(1,4)
K=2048
cross=2*h+2/(h*K)*(2*h+16/h)
cx=-1+F(9,16)+cross/2
cd=2*h*h-F(9,16)+cross/2+2/(h*K)+h/(2*K)*(1+6/h**2)
assert max(cx,cd)<-F(1,32)
assert 2/(h*K)<F(9,32)
assert 16*K**2/h**2==2**30
print("window coefficients",cx,cd)
print("exact arithmetic checks passed")
