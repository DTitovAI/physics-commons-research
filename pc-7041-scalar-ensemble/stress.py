"""Exact four-site model of the occupation variation, including two wrong controls."""
from fractions import Fraction as F
from itertools import product

idx=range(4)
base=[[F(z,2) for z in row] for row in
      [(1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)]]
def spectral(e,i,j):
    return sum(val*v[i]*v[j] for val,v in zip(e,base))
g=[[spectral([2,1,0,0],i,j) for j in idx] for i in idx]
T=[[spectral([0,1,4,4],i,j) for j in idx] for i in idx]
def quad(A,v):
    return sum(A[i][j]*v[i]*v[j] for i in idx for j in idx)
count=fail_no_rank=fail_half=0
for b in product(range(-2,3),repeat=4):
    # w^2=3/4 is constant, so the rank-one term is rational.
    dg=[[F(3,4)*b[i]*b[j]-F(b[i]**2+b[j]**2,2)*g[i][j] for j in idx] for i in idx]
    assert all(dg[i][i]==0 for i in idx)
    dt=sum(T[i][j]*dg[j][i] for i in idx for j in idx)
    dn=quad(dg,base[0])
    proj=F(3,4)*sum(x*y for x,y in zip(b,base[0]))**2
    assert dn==proj-F(1,2)*sum(x*x for x in b)
    residual=sum(sum(x*y for x,y in zip(b,v))**2 for v in base[2:])
    assert dt+dn==F(9,4)*residual>=0
    fail_no_rank+=int(dt+dn-proj<0)
    fail_half+=int(dt+dn-proj/2<0)
    count+=1
assert fail_no_rank and fail_half
print(count,'directions checked, false negatives omitting / halving projector',fail_no_rank,fail_half)
# Alternative separation proof at the level of all cluster bounds.
for k in range(1,50):
    d=F(1,10*k)
    E=[0,-1,-2,-2,-3]
    m=[min(E[n-j]-j*d for j in range(n+1)) for n in [2,3]]
    assert m==[-2,-2-d] and E[4]+m[0]<2*m[1]
print('49 checks of alternative dissociation inequalities')
