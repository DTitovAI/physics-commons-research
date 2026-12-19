"""Two exact finite checks of the angular integral for pairs on S^3."""
from fractions import Fraction as F
from math import factorial as fac, comb
from itertools import product

def moment(k):
    if k%2: return F(0)
    n=k//2
    return F(comb(2*n,n),4**n*(n+1))

# The integral over SO(4) of exp(t Tr(M^T O)), M of rank at most two.
# S=sum of squared singular values and D=product of squared singular values.
def haar(x,y,a,b,c,d,k):
    if k%2:return F(0)
    n=k//2
    S=a*a+b*b+c*c+d*d+2*((a*d+b*c)*x+(a*c+b*d)*y+(a*b+c*d)*x*y)
    D=(a*b-c*d)**2*(1-x*x)*(1-y*y)
    return sum(F(comb(n,2*i),2*i+1)*S**(n-2*i)*(4*D)**i for i in range(n//2+1))/(4**n*fac(n)*fac(n+1))

# Triangular matrix [[a,c],[0,b]]. z is the cosine at the shared corner.
# Average exp(t[(b*x+c+a*y)*z + sqrt(1-z^2)(B U + A V)]).
# U,V are independent uniform on [-1,1] on taking the two S^2 projections.
def via_corner(x,y,a,b,c,k):
    total=F(0)
    for i in range(k//2+1):
        for j in range((k-2*i)//2+1):
            l=k-2*i-2*j
            m=sum((-1)**h*comb(i+j,h)*moment(l+2*h) for h in range(i+j+1))
            total+=m*(b*x+c+a*y)**l*(b*b*(1-x*x))**i*(a*a*(1-y*y))**j/(fac(l)*fac(2*i+1)*fac(2*j+1))
    return total

xs=list(map(F,[-1,0,1]))+[F(-2,3),F(1,4)]
count=0
for x,y,(a,b,c) in product(xs,xs,[(2,3,1),(2,1,0),(0,1,2),(F(2,3),F(1,4),F(7,9))]):
    for k in range(13):
        assert haar(x,y,a,b,c,0,k)==via_corner(x,y,a,b,c,k)
        count+=1
print('Exact coefficient checks through degree 12:',count)
# Failure if a fourth link is simply ignored, even for perpendicular pairs.
delta=haar(F(0),F(0),2,3,1,1,2)-via_corner(F(0),F(0),2,3,1,2)
assert delta==F(1,8)
print('Restoring a fourth link, change of second coefficient:',delta)
# A naive two-label expansion has a negative conditional minor at x^2=1/2, y=0.
var=moment(4)-moment(2)**2
minor=var*(4*F(1,2)-1)*(4*F(0)-1)/9
assert minor==F(-1,144)
print('Conditional moment minor for two direct labels:',minor)
# Extract the t^2 xy and t^4 x^2 y^2 coefficients by finite differences on {-1,0,1}.
def coeffs(m):
    def fun(x,y,k):return haar(F(x),F(y),*m,k)
    u=sum(F(x*y,4)*fun(x,y,2) for x,y in product((-1,1), repeat=2))
    w={-1:F(1,2),0:F(-1),1:F(1,2)}
    v=sum(w[x]*w[y]*fun(x,y,4) for x,y in product(w,repeat=2))
    return u,v
for m in product(range(3),repeat=4):
    a,b,c,d=m
    u,v=coeffs(m)
    assert 4*u==a*b+c*d
    assert (4*u)**2/36-v==F(a*b*c*d,36)
print('Fourth order obstruction checked for 81 matrices')

# Leading coefficients in one or both angles by finite differences.
def leading(f,n):
    return sum((-1)**(n-i)*comb(n,i)*f(F(2*i-n,n)) for i in range(n+1))*F(n,2)**n/fac(n)
for m in product(range(4),repeat=4):
    a,b,c,d=m
    P=a*d+b*c
    R=a*b+c*d
    H=(a*b-c*d)**2
    def poly(n,x,y):
        return haar(x,y,*m,2*n)*(4**n*fac(n)*fac(n+1))
    for y in (F(1),F(-1)):
        for n in (1,2):
            assert leading(lambda x:poly(n,x,y),n)==(2*(P+R*y))**n
    def diagonal(n):
        return leading(lambda y:leading(lambda x:poly(n,x,y),n),n)
    assert diagonal(2)==4*R**2+F(4*H,3)
    assert diagonal(4)==16*(R**4+2*R**2*H+F(H**2,5))
    assert (0<H<R*R)==(min(m)>0 and a*b!=c*d)
print('Leading joint and endpoint identities through degree 8 checked on 256 matrices')
