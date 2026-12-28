"""Algebraic and spherical checks of (1), (5), (6) and (10)-(11)."""
from fractions import Fraction as Q
from itertools import product
from math import prod, sqrt
import sys
if not __debug__: raise RuntimeError("assertions required")
axes=range(3)
pairs=list(product(range(2),repeat=2))
I=(1,0,0,1)
sigma=[(0,1,1,0),(0,-1j,1j,0),(1,0,0,-1)]
def mm(a,b):
    return tuple(sum(a[2*i+k]*b[2*k+j] for k in range(2)) for i,j in pairs)
def adj(a): return tuple(a[2*j+i].conjugate() for i,j in pairs)
def delta(i,j): return int(i==j)
def hv(a):return tuple((x+y)/2 for x,y in zip(a,adj(a)))
def scale(a,t):return tuple(x*t for x in a)
def tr(a):return a[0]+a[-1]
for i,j,k,l in product(axes,repeat=4):
    target=delta(i,j)*delta(k,l)-delta(i,k)*delta(j,l)+delta(i,l)*delta(j,k)
    assert hv(mm(mm(sigma[i],sigma[j]),mm(sigma[k],sigma[l])))==scale(I,target)
c=[scale(mm(sigma[2],sigma[i]),-1) for i in range(2)]
for a in range(2):
    assert hv(mm(c[a],mm(c[0],c[1])))==(0,)*4
for x,y in [(1,0),(0,1),(3,-7)]:
    C=[[x,y],[y,-x]]
    assert all(sum(C[i][j]*mm(c[i],c[j])[k] for i,j in product(range(2),repeat=2))==0 for k in range(4))
print("Pauli four-product: 81 cases. Skew connection and trace-free shear checks passed.")
# Each unit derivative d_{ij,k} of a symmetric metric, every leading normal.
count=0
for p,q,k in product(axes,repeat=3):
    if p>q:continue
    def diff(i,j,l):return int(sorted([i,j])==[p,q] and k==l)
    for normal in axes:
        lhs=[0]*4
        for a,i,j in product(axes,repeat=3):
            if a==normal:continue
            w=diff(a,j,i)-diff(a,i,j)  # twice omega_ij(e_a)
            mat=hv(mm(mm(sigma[normal],sigma[a]),mm(sigma[i],sigma[j])))
            for t in range(4):lhs[t]+=w*mat[t]
        flux=sum(diff(i,normal,i)-diff(i,i,normal) for i in axes)
        assert tuple(lhs)==scale(I,2*flux) # lhs is eight times F
        count+=1
print("ADM first jet:",count,"metric-derivative / normal cases.")
def oddprod(n):return prod(range(1,n+1,2))
def avg(powers):
    if any(t%2 for t in powers):return Q(0)
    return Q(prod(oddprod(t-1) for t in powers),oddprod(sum(powers)+1))
# w=x^a grad x_j. Average the divergence and compare its dipole with -w.grad x_i.
def plus(p,j):return tuple(n+(i==j) for i,n in enumerate(p))
def minus(p,j):return tuple(n-(i==j) for i,n in enumerate(p))
tests=bad=0
for p in product(range(5),repeat=3):
    if sum(p)>4:continue
    for j in axes:
        def divterm(q):
            return (p[j]*avg(minus(q,j)) if p[j] else 0)-(sum(p)+2)*avg(plus(q,j))
        assert divterm(p)==0
        for i in axes:
            d=divterm(plus(p,i))
            z=delta(i,j)*avg(p)-avg(plus(plus(p,i),j))
            assert d+z==0
            bad+=int(d!=0)
            tests+=1
assert bad>0
print("Bondi shift dipoles:",tests,"exact cancellations. Omitting Z fails",bad,"tests.")
for i in axes:
    assert avg(plus(plus((0,0,0),i),i))==Q(1,3)
# Test the chiral square for nontrivial signs, arbitrary complex data, and a boost.
for A,B,u,v,t in [(-3,4,1+3j,1-5j,3-4j),(2,8,-1+2j,3j,1+1j),(0,2,2,4,4)]:
    sq=lambda a:(a.conjugate()*a).real
    q=2*sq(t)/B-A*sq(u)/2
    phi=2*(v.conjugate()*t).real-A*sq(u)/2-B*sq(v)/2
    assert phi==q-B*sq(v-2*t/B)/2
    for d in [0.5,2.]:
        grad=(3+4j)
        up=u/d
        tp=(t-grad*u/2)/d+grad*up/2
        assert 2*sq(tp)/(B/d**2)-A*d**2*sq(up)/2==q
        assert sq(up)/(B/d**2)==sq(u)/B
for R,a in product([Q(1,2),Q(1),Q(3)],[Q(0),Q(1),Q(2)]):
    A,B=2/R-2*a,2/R+2*a
    assert R/2*(1-R**2*A*B/4)==a*a*R**3/2
    assert R/2*(4-R**2*A*B/4)-a*a*R**3/2==3*R/2
print("Boundary square, boosts, flat normalization, trapped and marginal round examples passed.")
