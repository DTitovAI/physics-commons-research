"""Finite controls of the Clifford matrices, determinant and ratio in comparison.md."""
from fractions import Fraction as F
from itertools import product
assert __debug__

# In an oriented Pauli frame c1=-i sigma2, c2=i sigma1.
c1=[[0,-1],[1,0]]
c2=[[0,1j],[1j,0]]
assert [[c1[i][j]-1j*c2[i][j] for j in range(2)] for i in range(2)]==[[0,0],[2,0]]
assert [[sum(c1[i][m]*c2[m][j] for m in range(2)) for j in range(2)] for i in range(2)]==[[-1j,0],[0,1j]]

def determinant(p,q):
    return p[0]*q[1]-p[1]*q[0]
def gram(p,q):
    return (sum(t*t for t in p),sum(x*y for x,y in zip(p,q)),sum(t*t for t in q))
def determinant_sym(m):
    a,b,d=m
    return a*d-b*b
for t in [F(1,6),F(1,2),F(2,3)]:
    u=(F(2),F(-1))
    v=(F(-1),F(3))
    assert determinant(u,tuple(t*x for x in v))==t*determinant(u,v)
    A=gram(u,v)
    B=gram((u[0]/2,u[1]/3),(v[0]/2,v[1]/3))
    assert determinant_sym([t*(a-t*t*b) for a,b in zip(A,B)])==t*t*determinant_sym(A)*(1-t*t/4)*(1-t*t/9)

count=0
for m in (F(1),F(4,3),F(5,2),F(11,10)):
    for a,b in product(range(1,10), repeat=2):
        mu=[F(a,10)/m,F(b,10)/m]
        def quotient_sq(x):
            return (1-x*mu[0])*(1-x*mu[1])/(m-x)**2
        for i in range(10):
            x,y=m*i/11,m*(i+1)/11
            assert quotient_sq(x)<quotient_sq(y)
            count+=1
    for i in range(10):
        x=m*i/11
        assert (1-x/m)**2/(m-x)**2==1/m**2
r=F(1,2)
assert 1-r==F(1,2) and (1-r*r)/2==F(3,8)
print('Clifford sign, determinant scaling and spherical control passed.')
print('Strict two-mode ratio comparisons:', count, 'plus equality controls.')
print('These are algebra checks. No metric or spectrum is inferred from the input grids.')
