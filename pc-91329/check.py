"""Exact checks for PC-91329. Python standard library."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd
from functools import reduce

# Gaussian integers and then Z[i,omega], omega^2 = -1-omega.
def add(z,w):return (z[0]+w[0],z[1]+w[1])
def neg(z):return (-z[0],-z[1])
def mul(z,w):return (z[0]*w[0]-z[1]*w[1],z[1]*w[0]+z[0]*w[1])
def prod(a,b):
    x,y=a;u,v=b
    return (add(mul(x,u),neg(mul(y,v))),
            add(add(mul(y,u),mul(x,v)),neg(mul(y,v))))
def conv(p,q):
    a=[(0,0)]*(len(p)+len(q)-1)
    for j,z in enumerate(p):
        for k,w in enumerate(q):a[j+k]=add(a[j+k],mul(z,w))
    return a
def quartic(triple):
    p=[[(a,b),(2*c,0),(-a,b)] for a,b,c in triple]
    v=[]
    for j in range(3):
        u=p[j]
        v.append(conv([u[1],add(u[2],u[2])],conv(p[(j+1)%3],p[(j+2)%3])))
    a=[(add(x,neg(z)),add(y,neg(z))) for x,y,z in zip(*v)]
    assert a[5]==((0,0),(0,0))
    return a[:5]
def det(a):
    if len(a)==0:return 1
    return sum((-1)**j*c*det([row[:j]+row[j+1:] for row in a[1:]])
               for j,c in enumerate(a[0]) if c)
def line(r):
    g=reduce(gcd,r)
    if next(x for x in r if x)<0:g=-g
    return tuple(x//g for x in r)
def proposal():
    triples=[[(3,-1,3),(1,0,-3),(-2,-1,-2)],
             [(1,2,0),(-3,-2,3),(-1,-2,-3)]]
    def undo(t):return [x[j:]+x[:j] for j,x in enumerate(t)]
    a,b=map(undo,triples)
    assert len(set(map(line,a+b)))==6
    assert det(a)!=0 or det(b)!=0
    u,v=quartic(a),quartic(b)
    j,k=next((j,k) for j,k in combinations(range(5),2) if prod(u[j],v[k])!=prod(u[k],v[j]))
    print("proposal triples after local rotations",a,b)
    print("ordinary determinants",det(a),det(b))
    print("unequal cross products at coefficients",j,k,prod(u[j],v[k]),prod(u[k],v[j]))
    assert all(prod(u[j],u[k])==prod(u[k],u[j]) for j,k in combinations(range(5),2))
def asymmetric():
    rows=[
        [(1,0,1),(3,4,1),(3,-4,2)],
        [(3,-4,1),(1,0,2),(3,4,3)],
        [(3,4,2),(3,-4,3),(1,0,4)],
        [(1,0,3),(1,2,5),(1,-2,3)],
        [(1,-2,2),(1,0,6),(1,2,2)],
        [(1,2,1),(1,-2,4),(1,0,5)]]
    jac=[]
    for col in zip(*rows):
        assert len(set(map(line,col)))==6
        assert any(det(q) for q in combinations(col,3))
    for row in rows:
        p=(1,0);l=[F(1)]
        for a,b,c in row:
            p=mul(p,(a,b))
            l.extend([F(-2*b*c,a*a+b*b),F(2*a*c,a*a+b*b)])
        assert p[1]==0 and p[0]!=0
        jac.append(l)
    minors=[det([r[:j]+r[j+1:] for r in jac]) for j in range(7)]
    assert any(minors)
    print("six exact real products, six distinct spanning axes per site")
    print("Jacobian minors by omitted column",', '.join(map(str,minors)))
    bad=rows[0][:]
    bad[0]=(1,1,1)
    assert reduce(mul,[(a,b) for a,b,c in bad])[1]!=0
    print("changed-axis negative control passed")
if __name__=='__main__':
    proposal()
    asymmetric()
