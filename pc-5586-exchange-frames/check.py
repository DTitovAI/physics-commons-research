"""Exact moment, budget and obstruction checks. No discretization of orbitals."""
from fractions import Fraction as F
from math import comb,prod

def row(n,e,b,delta,expected):
    def m(j):
        return prod(F(e+2*i,n*e+2*i) for i in range(j))
    def a(j,k):
        return sum(comb(j,i)*b**(j-i)*m(i+k) for i in range(j+1))
    r=a(3,1)/a(3,0)
    t=a(3,2)/a(3,0)
    l1=(r-F(1,n))/(1-F(1,n))
    c2=F(n*(e*n+2),2)
    gain=c2*l1**2/n
    assert gain>=1
    l2=t-(2+F(4,e))*(r-t)/(n-1)+(1+F(2,e))*(1-2*r+t)/((n-1)*(n-1+F(2,e)))
    # independent calculation via Gram-Schmidt on 1,u,u^2
    slope=(m(3)-m(2)*m(1))/(m(2)-m(1)**2)
    alt=(t-m(2)-slope*(r-m(1)))/(1-m(2)-slope*(1-m(1)))
    assert 0<l2==expected==alt
    cost=a(4,0)**3/a(3,0)**4/n
    cube=cost*(1+F(2,3)*l2*delta)**3
    assert cube<1
    print('rank',n,'field',e,'linear gain',gain,'lambda2',l2)
    print('cubic cost before Gram',cost,'after Gram',cube)
    if n==3 and e==2:
        assert cost==F(80,81)
        assert cost*(1+F(2,3)*l2*F(1,20))**3>1

row(3,2,F(0),F(1,25),F(1,7))
row(3,1,F(2,25),F(1,25),F(49000,237941))
row(4,1,F(229,5000),F(1,200),F(309687500,1731594677))
low=F(117,200)
assert (4*low-1)**2<F(9,5)
ell=7*(1-low)/3
assert ell<1 and 35*F(4,7)**4>4*ell**3
print('rank four complex minimum cubic cost exceeds',35*F(4,7)**4/ell**3)
# Projection I-ww* has unequal class masses, including a class below 1/2.
for q in [[F(9,10),F(1,20),F(1,30),F(1,60)],[F(1,7)]*7,[F(1,32)]*32]:
    assert sum(q)==1
    p=[1-t for t in q]
    for i,a in enumerate(p):
        c=a*a
        for j,d in enumerate(p):
            if i==j:continue
            b=F(1,2)+(a-d)/2
            assert b<=a and 1-b<=d
            c-=q[i]*q[j]*b/(1-b)
        assert c>=0
print('edge coefficients nonnegative, exact checks passed')
