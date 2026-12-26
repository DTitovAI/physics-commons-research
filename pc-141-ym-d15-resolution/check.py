"""Exact arithmetic checks of the reflected packet estimates."""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import product
# cone normalization at x=0, pi removed
assert 4*(Q(1,3)-Q(2,5)+Q(1,7))*factorial(7)==1536
# 6^2>3 pi^2, [a,2a] is contained in [exp(-7),exp(-6)]
assert 3*Q(22,7)**2<30
e0=sum(Q(1,factorial(j)) for j in range(13))
e1=e0+Q(14,13*factorial(13))
a=Q(1,1024)
assert a*e0**7>1 and 2*a*e1**6<1
# Evaluate the Gram matrix of shifted Legendre polynomials by integrating
# monomials of z, independently of the orthogonality formula.
def leg(j):
    c=[0]*(j+1)
    for r in range(j+1):
        m=(-1)**(j-r)*comb(j,r)*comb(j+r,r)
        for i in range(r+1):c[i]+=m*comb(r,i)*(-1)**(r-i)*1024**i
    assert sum(map(abs,c))<=4104**j
    return c
def gram(k):return ((2*a)**(k+1)-a**(k+1))/(k+1)
def pair(p,q):
    return sum(x*y*gram(i+j) for i,x in enumerate(p) for j,y in enumerate(q))
for i,j in product(range(11),repeat=2):
    assert pair(leg(i),leg(j))==(a/(2*i+1) if i==j else 0)
# Check a deliberately cancelling polynomial at the left endpoint.
for n in range(1,12):
    p=leg(n-1)
    q=[comb(n-1,i)*(-a)**(n-1-i) for i in range(n)]
    for v in (p,q):
        assert pair(v,v)*n*n*4104**(2*(n-1))>=a*sum(x*x for x in v)
# Symbol of K, including all off-diagonal entries.
Z=list(product(range(-1,2),repeat=4))
for p,v in product(Z,repeat=2):
    c=sum(x*y for x,y in zip(p,v))
    f=[[2*(p[i]*v[j]+p[j]*v[i])-int(i==j)*c for j in range(4)] for i in range(4)]
    sq=sum(x*x for row in f for x in row)
    assert sum(f[i][i] for i in range(4))==0
    assert sq==8*sum(x*x for x in p)*sum(x*x for x in v)+4*c*c
    assert sq>=12*c*c
print('Cone factor 1536*pi and the timelike sampling interval verified')
print('121 shifted Legendre pairings, 22 lower bounds and 6561 tensor identities verified')
print('PASS')
