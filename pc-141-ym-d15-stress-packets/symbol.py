"""Projection, polarization, conservation and finite-matrix checks."""
import json
from itertools import product
from fractions import Fraction as Q
I=range(4)
def dot(v,w):return sum(a*b for a,b in zip(v,w))
def mat(A,v):return [dot(row,v) for row in A]
def kt(x,v):
    return [[(x[i]*v[j]+v[i]*x[j])/Q(2)-(i==j)*dot(x,v)/Q(4) for j in I] for i in I]
def inv(x,w):
    t=dot(x,x)
    return [2*(w[i]-x[i]*dot(x,w)/(3*t))/t for i in I]
def tf(a):
    t=sum(a[j][j] for j in I)/Q(4)
    return [[a[i][j]-(i==j)*t for j in I] for i in I]
n=0
for x in product(range(-1,2),repeat=4):
    if not any(x):continue
    for i0 in I:
        for j0 in range(i0,4):
            A=tf([[int((i,j) in [(i0,j0),(j0,i0)]) for j in I] for i in I])
            v=inv(x,mat(A,x))
            D=kt(x,v)
            assert not any(mat([[A[i][j]-D[i][j] for j in I] for i in I],x))
            assert inv(x,mat(D,x))==v
            n+=1
# U has real spatial and purely imaginary temporal rows. Store the latter divided by i.
m=3
p=[2,6,0]
E=7
assert E*E-dot(p,p)==m*m
u=[[int(i==k)+Q(p[i]*p[k],m*(E+m)) for i in range(3)]+[Q(p[k],m)] for k in range(3)]
for i,j in product(range(3),repeat=2):
    assert dot(u[i][:3],u[j][:3])-u[i][3]*u[j][3]==int(i==j)
    assert dot(u[i][:3],p)==E*u[i][3]
A,D=Q(-1,4),Q(5,12)
assert A+3*D==1 and -5*A-3*D==0
# The Cauchy-Schwarz size allows a singular model matrix. The Ward size cannot.
for k in range(2,33):
    t=Q(1,k)
    assert 1*t**4-(t**2)**2==0
    assert 1*t**4-(t**4)**2>t**4/2
print(json.dumps(dict(symbol_cases=n,polarizations=len(u),longitudinal=str(A),
                      transverse=str(D),schur_models=31)))
