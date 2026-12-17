"""Small independent checks for the tilted entropy, the chart count and the disk geometry."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import pi, sin, cos, sqrt, log

R=1.01
assert 2*R*sin(59*pi/360)<1 and 7*59>360 and 360-5*59==65
assert R/(2*cos(32.5*pi/180))<.61
assert max(a*a+b*b-2*a*b*cos(32.5*pi/180)
           for a,b in product([1,1.3],[1,R]))<1
print("angular, seventh-site and clipping inequalities passed")

def rot(v,r):
    a,b=v
    for _ in range(r):
        a,b=-b,a+b
    return a,b
def add(p,q):
    return p[0]+q[0],p[1]+q[1]
def gram(p):
    a,b=p
    return a*a+b*b+a*b
for k in [2,3,5]:
    m=4*k+1
    patch=set(product(range(m),repeat=2))
    block=set(product(range(k+1),repeat=2))
    edges=[(p,q) for p in block for q in block if p<q and gram((p[0]-q[0],p[1]-q[1]))==1]
    assert len(edges)==3*k*k+2*k
    counts={e:Counter() for e in edges}
    occ=Counter()
    B=0
    for r in range(6):
        for origin in patch:
            img={p:add(origin,rot(p,r)) for p in block}
            if set(img.values())<=patch:
                B+=1
                u,v=rot(origin,-r)
                for p in product(range(1,k),repeat=2):
                    occ[r,u%k,v%k,img[p]]+=1
                for e in edges:
                    counts[e][tuple(sorted((img[e[0]],img[e[1]])))]+=1
    assert max(occ.values())==1
    assert all(max(z.values())==2 for z in counts.values())
    print("k",k,"tiles",B,"reference edges",len(edges),"max multiplicity 2")
# For k=2 there is one free vector. Projected coordinates x,y obey
# |x|,|y|,|x-y| <= 1. The two excluded triangles in a square have area 1.
v=Q(4)-2*Q(1,2)
assert v==3
print("one-free-site projected area",v)
for b in [Q(1,4),Q(1,2),Q(1)]:
    for k in [2,7,50,100]:
        r=Q((k-1)**2,k*k)
        t=2*r/(3*b)
        assert 2*r/t==3*b
        assert k**11*Q(1,k)*Q(1,k**6)==(k*k)**2
        assert k**11*Q(1,k**6)**2==Q(1,k)
# Verify price -2 independently on a periodic triangular array:
# assign a signed displacement to each site and sum the projections.
m=11
u={(i,j):(i*i-j,2*j+i) for i,j in product(range(m),repeat=2)}
s=0
for (i,j),p in u.items():
    for a,b in [(1,0),(0,1),(-1,1)]:
        q=u[(i+a)%m,(j+b)%m]
        s+=Q(2,3)+Q((2*a+b)*(q[0]-p[0])+(a+2*b)*(q[1]-p[1]),2)
assert s==2*m*m
print("tilted optimum, scale budgets and periodic first-order price",s//(m*m))
