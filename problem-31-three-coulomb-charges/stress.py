"""Rational cross-checks. These sample identities, not a proof by enumeration."""
from fractions import Fraction as F
from itertools import product
from math import comb
from random import Random
R=Random(31)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det(a,b):return a[0]*b[1]-b[0]*a[1]
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(x,a):return tuple(x*y for y in a)
def mix(l,a):return tuple(dot(l,z) for z in zip(*a))
def mat(l,b):
    return tuple(tuple(sum(p*v[i]*v[j]/dot(v,v) for p,v in zip(l,b)) for j in range(2)) for i in range(2))
def mul(A,B):return tuple(tuple(dot(l,t) for t in zip(*B)) for l in A)
def hess(M):return tuple(tuple(3*x-int(i==j) for j,x in enumerate(row)) for i,row in enumerate(M))
def inv(a):return scale(1/dot(a,a),a)
def L(t):return (t[0],t[1],-sum(t))
def forms(a,l):
    x=mix(l,a)
    b=[sub(A,x) for A in a]
    r=[dot(v,v) for v in b];Z=dot(l,r)
    D=det(sub(a[1],a[0]),sub(a[2],a[0]))
    M=mat(l,b);d=det(*M)
    assert M[0][0]+M[1][1]==1
    assert d*r[0]*r[1]*r[2]==D*D*l[0]*l[1]*l[2]*Z
    return x,r,Z,M,d
def positive(a,l):
    x,r,Z,M,d=forms(a,l)
    assert d>0 and min(l)>0
    for z in [(1,0),(0,1),(1,-1),(3,4)]:
        u=L(z);v=mix(u,a)
        A=sum(w*w*rr/p for w,rr,p in zip(u,r,l))-dot(u,r)**2/Z
        B=(v[0]*v[0]*M[1][1]-2*v[0]*v[1]*M[0][1]+v[1]*v[1]*M[0][0])/d
        assert A==B
def inversion(a,l,x,r,Z,M):
    # Here q_i = l_i * (r[i])**(3/2), S=1, m=-Z.
    y=inv(x);ap=[inv(a[0]),inv(a[1]),a[2]]
    # Remove the common |x|^3 from the new three inverse-cube weights.
    p=[l[j]*dot(a[j],a[j]) for j in (0,1)]+[-Z]
    assert min(p)>0 and sum(p)==r[2]
    w=[t/sum(p) for t in p]
    X,rr,ZZ,N,dN=forms(ap,w)
    assert X==y and ZZ*r[2]==-l[2]
    P=tuple(tuple((i==j)-2*x[i]*x[j]/r[2] for j in range(2)) for i in range(2))
    assert mul(mul(P,hess(M)),P)==hess(N)
    assert dN>=F(2,9)
    positive(ap,w)
# Fourth derivative recovered by solving g^3 = product(1+s*z) coefficient by coefficient.
four=0
for z in product(range(-6,7),repeat=3):
    a,b,c=map(F,z);rhs=[1,a+b+c,a*b+b*c+c*a,a*b*c,0]
    g=[F(1)]
    for k in range(1,5):
        low=sum(g[i]*g[j]*g[h] for i,j,h in product(range(k),repeat=3) if i+j+h==k)
        g.append((rhs[k]-low)/3)
    assert (g[4]<0 if len(set(z))>1 else g[4]==0) and g[2]<=0
    four+=1
np=nm=ni=nn=0
for i in range(2300):
    a=[(F(R.randrange(-8,9)),F(R.randrange(-8,9))) for j in range(2)]+[(F(0),F(0))]
    if not det(a[0],a[1]):continue
    t=[F(R.randrange(1,15)) for j in range(3)]
    positive(a,[k/sum(t) for k in t]);np+=1
    w=F(R.randrange(1,60),10)
    l=[(1+w)*v/(t[0]+t[1]) for v in t[:2]]+[-w]
    x,r,Z,M,d=forms(a,l);nm+=1
    if d>=F(2,9):
        assert Z<0
        inversion(a,l,x,r,Z,M);ni+=1
    t1,t2=t[:2];l=[-t1,-t2,1+t1+t2]
    assert forms(a,l)[-1]<0;nn+=1
# Explicit degenerate center, at the origin with sites (+-1,-1),(0,2).
a=[(F(-1),F(-1)),(F(1),F(-1)),(F(0),F(2))]
l=[F(1,3)]*3
assert forms(a,l)[-1]==F(2,9)
positive(a,l)
# Deliberately wrong operation: inverting V without the level correction.
assert ni>10
a=[(F(-1),F(-1)),(F(1),F(-1)),(F(0),F(0))]
l=[F(3,2),F(3,2),F(-2)]
x,r,Z,M,d=forms(a,l)
assert d>F(2,9) and Z<0
inversion(a,l,x,r,Z,M)
assert mix([F(1,2)]*2,[inv(t) for t in a[:2]])!=inv(x)
print('cubed series',four,'positive triples',np,'mixed triples',nm,'negative-S tests',nn)
print('positive image and Hessian congruence tests',ni+1)
print('singular planar Hessian test passed, omitted level term detected')
