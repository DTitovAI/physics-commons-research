"""Small exact Stokes blocks for hierarchy.md. Python 3, standard library."""
from fractions import Fraction as F
from math import prod
from itertools import product
if not __debug__: raise SystemExit("Enable assertions")

O=(0,0,0)
def polys(d):
    return [a for a in product(range(d+1),repeat=3) if sum(a)<=d]
def shift(a,j,n):
    return tuple(t+(n if i==j else 0) for i,t in enumerate(a))
def moment(a):
    if any(t%2 for t in a):return F(0)
    def odd(t):return prod(range(1,t+1,2))
    return F(3*prod(odd(t-1) for t in a),odd(sum(a)+3))
def add(*ps):
    ans={}
    for p in ps:
        for a,x in p.items():ans[a]=ans.get(a,0)+x
    return {a:x for a,x in ans.items() if x}
def mul(p,q):
    return add(*({tuple(i+j for i,j in zip(a,b)):x*y}
                 for a,x in p.items() for b,y in q.items()))
def derivative(p,i):
    return {shift(a,i,-1):x*a[i] for a,x in p.items() if a[i]}
def grad(p):return [derivative(p,i) for i in range(3)]
def div(v):return add(*(derivative(z,i) for i,z in enumerate(v)))
def energy(u,v):
    return sum(inner(grad(x),grad(y)) for x,y in zip(u,v))
def inner(u,v):
    return sum(moment(a)*value for f,g in zip(u,v) for a,value in mul(f,g).items())
def scaled(p,k):return {a:k*x for a,x in p.items() if x*k}
def times(s,v):return [mul(s,p) for p in v]
def vec(i,p):return [p if t==i else {} for t in range(3)]
def plus(u,v):return [add(x,y) for x,y in zip(u,v)]
x,y,z=[{shift(O,i,1):F(1)} for i in range(3)]
wall=add({O:F(1)},*({shift(O,i,2):F(-1)} for i in range(3)))
def force(u,p):
    return [add(scaled(div(grad(f)),-1),d) for f,d in zip(u,grad(p))]
def solve(axes,targets):
    # Invert square column map and apply to several right sides.
    n=len(axes)
    m=[list(row) for row in zip(*(axes+targets))]
    assert len(m)==n
    for j in range(n):
        i=next(i for i in range(j,n) if m[i][j])
        m[j],m[i]=m[i],m[j]
        m[j]=[t/m[j][j] for t in m[j]]
        for i in range(n):
            if i==j or not m[i][j]:continue
            m[i]=[a-m[i][j]*b for a,b in zip(m[i],m[j])]
    return list(zip(*(row[n:] for row in m)))

def stokes(D,flist):
    A=polys(D)
    B=[a for a in polys(D+1) if a!=O]
    # In a zero-integral divergence polynomial the constant is redundant.
    def pack(f,r):
        return [F(p.get(a,0)) for p in f for a in A]+[F(r.get(a,0)) for a in B]
    modes=[(vec(i,mul(wall,{a:1})),{}) for i in range(3) for a in A]
    modes+=[([{}, {}, {}],{b:F(1)}) for b in B]
    cols=[pack(force(u,p),div(u)) for u,p in modes]
    ans=solve(cols,[pack(f,{}) for f in flist])
    W=[]
    for cs,f in zip(ans,flist):
        u,p=[{},{},{}],{}
        for c,(v,q) in zip(cs,modes):
            if c:
                u=plus(u,[scaled(h,c) for h in v])
                p=add(p,scaled(q,c))
        assert force(u,p)==f and div(u)=={}
        W.append(u)
    G=[[inner(u,f) for f in flist] for u in W]
    assert G==[[energy(u,v) for v in W] for u in W]
    assert all(g>=0 for i,r in enumerate(G) for j,g in enumerate(r) if i==j)
    print('D =',D,'dimension =',len(cols),'right sides =',len(W))
    return W,G

# Test v_j=(1-r^2)e_j and projected magnetic field e_x.
# Forces 2(x e_j - delta_{j,x} position) have two rotation rows.
fields=[[{},scaled(y,-2),scaled(z,-2)],vec(1,scaled(x,2)),vec(2,scaled(x,2))]
W,H=stokes(1,fields+[fields[1]])
m=F(2,175)
assert H==[[0,0,0,0],[0,m,0,m],[0,0,m,0],[0,m,0,m]]
U=times(wall,[scaled(y,-1),x,{}])
assert W[1]==[scaled(f,F(1,10)) for f in U]
a=inner(U,fields[1])
assert a==F(4,35) and a*a/H[1][1]==energy(U,U)==F(8,7)
print('Singular 4-row Gram. Nonzero entries',m,'and minimum squared budget',F(8,7))

# Test larger forces with a pressure gradient, a radial factor, and mixed monomials.
rot=times(wall,fields[1])
p=mul(mul(x,z),mul(y,y))
f=[mul(x,mul(y,x)),mul(z,y),mul(x,z)]
W,H=stokes(3,[rot,grad(p),f,plus(f,grad(p)),fields[1]])
assert W[1]==[{}, {}, {}] and W[2]==W[3]
assert H[0][0]*H[-1][-1]>H[0][-1]**2>0
print('Mixed block',H[0][0],H[0][-1],H[-1][-1])
print('All pressure, divergence, gradient-energy and exact row identities pass.')
