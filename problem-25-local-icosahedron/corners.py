"""Finite checks on the standard icosahedron, using integer pairs for A+B*g, g^2=g+1."""
from itertools import combinations,product
if not __debug__:raise RuntimeError('enable assertions')
def add(*xs):return tuple(map(sum,zip(*xs)))
def mul(x,y):
    a,b=x;c,d=y
    return a*c+b*d,a*d+b*c+b*d
def scale(h,x):return tuple(h*a for a in x)
def dot(x,y):return add(*(mul(a,b) for a,b in zip(x,y)))
def plus(*xs):return tuple(add(*v) for v in zip(*xs))
def sign(x):
    a,b=x;u=2*a+b
    if b<0:return -sign((-a,-b))
    if b==0:return (u>0)-(u<0)
    return 1 if u>=0 or u*u<5*b*b else -1
V=[]
for i,j in product([1,-1],repeat=2):
    x=((0,0),(i,0),(0,j))
    V.extend([x[k:]+x[:k] for k in range(3)])
D2=((0,-1),(-1,0),(-1,1))
for x in V:
    u=dot(x,D2)
    assert any(all(scale(2,a)==add(scale(2,c),mul(u,b)) for a,b,c in zip(x,D2,y)) for y in V)
E,F=([plus(*s) for s in combinations(V,n) if all(dot(x,y)==(0,1) for x,y in combinations(s,2))] for n in (2,3))
assert (len(V),len(E),len(F))==(12,30,20)
def check(A,B,num,den):
    # Compare positive dots by squaring. Antipodes are not maximizers.
    tight=False
    for x,y in product(A,B):
        if x==y:continue
        d=dot(x,y)
        if sign(d)<=0:continue
        r=add(scale(den,mul(d,d)),scale(-1,mul(num,mul(dot(x,x),dot(y,y)))))
        assert sign(r)<=0
        if r==(0,0) and sign(d)>0:tight=True
    assert tight
check(V,V,(1,0),5)
check(E,E,(1,1),4)
check(F,F,(5,0),9)
check(E,F,(1,1),3)
print('12 vertices, 30 edges, 20 faces. Verified the third mirror and four sharp corner bounds.')
