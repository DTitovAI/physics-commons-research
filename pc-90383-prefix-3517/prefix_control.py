"""Recompute the two determinants from the rational functions without a CAS."""
from fractions import Fraction as F
from math import comb
assert __debug__
def terms(b):
    k=1+b
    m=4*(1+b*b)/k**2-1-2*b/k**3
    n=4/((1-b)*k*k)+2/k**3
    def r(x):
        return 1/(1+x)**2+(b-1)/k**3-4*b*b/((1-b)*k**2)
    return m,n,r(F(0)),r(b)
b,e=F(49,100),F(1,100)
m,n,r0,rb=terms(b)
old=m+4*b**3/((1-b)*(1+b)**2)
# h=+10 and -10 on successive half intervals of [0,e].
qhi=4*(1+b*b)/(1+b)**2-1/(1+e)**2+2*e*e
assert qhi<F(126,100)<F(135,100)<old
print('Step variation. Q upper estimate',round(float(qhi),9),'old claimed minimum',round(float(old),9))
def det(x,j):
    b=x/(1+2*x)
    m,n,*r=terms(b)
    return (m*n-(r[j]/b)**2)*((1-b)*(1+b)**3)**2*(1+2*x)**6
for j in range(2):
    # Clearing the denominators gives a polynomial of degree at most six.
    # Interpolate at seven nonzero points. No use of the old numerator lists.
    co=[F(0)]*7
    for i in range(1,8):
        basis=[F(1)]
        for k in range(1,8):
            if k==i:continue
            new=[F(0)]*(len(basis)+1)
            for a,v in enumerate(basis):
                new[a]-=v*k/(i-k)
                new[a+1]+=v/(i-k)
            basis=new
        for a,v in enumerate(basis):
            co[a]+=v*det(F(i),j)
    assert all(v.denominator==1 and v>0 for v in co)
    print('Endpoint',j,tuple(map(int,co)))
    for x in [F(1,319),F(1,2),F(235,19),F(78323)]:
        assert det(x,j)==sum(v*x**i for i,v in enumerate(co))
    b=F(1,2)
    m,n,*r=terms(b)
    assert co[-1]==64*(m*n-(r[j]/b)**2)*((1-b)*(1+b)**3)**2
# At cell zero, bar d_0/d_0 >= 1. For Z(x)=x near zero the term is >= h^2/2.
for N in (8,32,128,512):
    h=F(1,N)
    assert h*h/2 > h**3
print('The cell-zero ratio to h^3 is bounded below by 1/(2h) on the linear test.')
