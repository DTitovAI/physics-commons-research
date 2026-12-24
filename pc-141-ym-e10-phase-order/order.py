"""Exact finite-dimensional check of the local stationary regression and of the order test."""
from fractions import Fraction as F
from itertools import product
import json
p=(F(1,3),F(2,3))
r=(F(1,4),F(3,4))
def gram(a,b):
    return sum(p[i]*(a[2*i]*b[2*i]+a[2*i+1]*b[2*i+1]) for i in range(2))
def add(a,b,k=1):
    return tuple(x+k*y for x,y in zip(a,b))
def D(a):
    return (0,(1-r[0])*a[1],0,(1-r[1])*a[3])
def opt(a):
    return (0,-a[1]/(1-r[0]),0,-a[3]/(1-r[1]))
def K(a):return gram(a,a)
def station(a):
    b=add(a,D(opt(a)))
    assert b[1]==b[3]==0 and gram(b,D(a))==0
    return K(b)
def J(a):
    return (a[0]**2+a[1]**2,3,a[2]**2+a[3]**2,-2)
q=F(1,2)
g=tuple((x-q)*(1-x)**2 for x in r)
assert g==(-F(9,64),F(1,64)) and sum(g)/2==-F(1,16)
Y=(g[0],F(6,5),g[1],F(-8,3))
val=[]
n=0
for a in product(range(-2,3),repeat=4):
    if not K(a):continue
    ap=add(J(a),Y)
    am=add(J(a),Y,-1)
    s=(station(ap)-station(am))/(4*K(a))
    assert s==sum(p[i]*J(a)[2*i]*g[i] for i in range(2))/K(a)
    val.append(s)
    for c in [(0,1,0,2),(-1,-5,3,4),opt(am)]:
        delta=K(add(ap,D(opt(ap))))-K(add(am,D(c)))-4*max(g)*K(a)
        assert delta<=0
        n+=1
assert (min(val),max(val))==g
a=(0,0,1,0)
ap=add(J(a),Y)
am=add(J(a),Y,-1)
assert K(add(ap,D(opt(ap))))-K(add(am,D(opt(am))))==4*g[1]*K(a)>0
print(json.dumps(dict(ratios=len(val),comparisons=n,least=str(min(val)),largest=str(max(val)),equal_weight_average=str(sum(g)/2))))
