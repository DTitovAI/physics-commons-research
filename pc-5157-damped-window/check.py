"""Exact verification of the qutrit generator and a finite sensitivity count."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb

def E(i,j):
    return [int(a==i and b==j) for a in range(3) for b in range(3)]
def plus(*terms):
    return [sum(row) for row in zip(*terms)]
def times(c,u):
    return [c*x for x in u]
def trace(u):
    return u[0]+u[4]+u[8]
def tr(u):
    return [u[3*j+i] for i in range(3) for j in range(3)]
def prod(u,v):
    return [sum(u[3*i+k]*v[3*k+j] for k in range(3)) for i in range(3) for j in range(3)]
def jump(v,u):
    h=prod(tr(v),v)
    return plus(prod(prod(v,u),tr(v)),times(Q(-1,2),plus(prod(h,u),prod(u,h))))
def sym(i,j,sign=1):
    return plus(E(i,j),times(sign,E(j,i)))
def L(h,u):
    a,b=((2,1) if h==1 else (1,2))
    return plus(times(100,plus(times(trace(u),E(0,0)),times(-1,u))),
                jump(sym(0,1),u),jump(sym(1,2),u),times(2,jump(plus(E(0,0),E(a,b)),u)))
def M0(x):
    return plus(times(Q(1,2),plus(L(1,x),L(2,x))),times(100,plus(x,times(-trace(x),E(0,0)))))
u=E(0,0)
assert L(1,u)[8]==L(2,u)[8]==0
term=times(Q(1,8),plus(L(2,L(1,u)),times(-1,L(1,L(2,u)))))
assert term[8]==Q(-1,4)
for i,diag in enumerate(((-1,1,0),(1,-3,2),(0,2,-2))):
    assert M0(E(i,i))==plus(*(times(x,E(j,j)) for j,x in enumerate(diag)))
for sign in (1,-1):
    x,y,z=[sym(i,j,sign) for i,j in [(0,1),(0,2),(1,2)]]
    assert M0(x)==plus(times(-3+sign,x),y)
    assert M0(y)==plus(x,times(Q(-5,2),y))
    assert M0(z)==times(Q(-5,2)+sign,z)
print('Nine columns in the population and coherence basis passed. First log correction 20 =',term[8])
# The three irreducible or linear pairs have distinct roots. Use an exact coprimality check.
def rem(a,b):
    while a and len(a)>=len(b):
        d=Q(a[-1],b[-1])
        for i,v in enumerate(b):
            a[len(a)-len(b)+i]-=d*v
        while a and not a[-1]:a.pop()
    return a
polys=[[6,6,1],[16,18,4],[2,1],[9,2],[3,2],[7,2]]
for p,q in combinations(polys,2):
    p,q=p[:],q[:]
    while q:p,q=q,rem(p,q)
    assert len(p)==1
print('Population and coherence factors are pairwise coprime. Damping margin:',100-4*8)
for n in range(1,11):
    for k in range(1,n+1):
        assert k*comb(n,k)==n*comb(n-1,k-1)
for r in range(1,13):
    z=Q(1,8)
    assert 2*((1+2*z)**r-1)<=4*r*z*(Q(5,4)**(r-1))
print('Marked-site counting n<=10 and endpoint absorption r<=12 passed.')
