"""Exact local tests for the proof. Python 3 standard library."""
from fractions import Fraction as F
from itertools import combinations
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))
def scale(t,x):
    return tuple(t*a for a in x)
def sub(x,y):
    return add(x,scale(-1,y))
def cross(x,y):
    a,b,c=x
    d,e,f=y
    return (b*f-c*e,c*d-a*f,a*e-b*d)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
zero=(0,0,0)
def vector(v,a):
    t=zero
    for c,p in zip(v,a):
        t=add(t,scale(c,p))
    return t
def q(v,a):
    # Polygon prefix sum, independent of the difference expansion
    acc=zero
    t=zero
    for c,p in zip(v,a):
        x=scale(c,p)
        t=add(t,cross(acc,x))
        acc=add(acc,x)
    return t
def atoms(n):
    return [tuple(int(i==j) for j in range(n)) for i in range(n)]
def differences(a):
    e=atoms(len(a))
    return [sub(x,y) for x,y in zip(e,e[1:])]
def bil(v,w,a):
    return sub(q(add(v,w),a),add(q(v,a),q(w,a)))
def expansion(a):
    dd=differences(a)
    for i,di in enumerate(dd):
        assert q(di,a)==scale(-1,cross(a[i],a[i+1]))
        for j in range(i+1,len(dd)):
            assert bil(di,dd[j],a)==cross(sub(a[i],a[i+1]),sub(a[j],a[j+1]))
    return len(list(combinations(dd,2)))
def rot(v,j):
    return v[j:]+v[:j]

arbitrary=[(3,-5,1),(-2,1,1),(8,1,1),(4,3,1),(1,-2,1),(1,1,1),(12,-3,1)]
print("ordered mixed difference identities:",expansion(arbitrary))
# Two adjacent tight edges viewed from (0,-1) with three collinear rays.
# These are local test configurations, not profiles in the sampling theorem.
for d in (16,64,256,1024):
    h=F(1,d)
    a=[(2+j*h,-1,1) for j in range(3)]+[(1,0,1),(-2,-1,1),(1,-2,1)]
    center=(0,-1,1)
    u=(0,0,0,F(1,3),F(1,3),F(1,3))
    e=atoms(6)
    dd=differences(a)
    rays=[]
    for i in (0,1):
        w=add(e[i+1],scale(a[i+1][0]/h,dd[i]))
        v=sub(u,w)
        assert vector(w,a)==center and vector(v,a)==zero
        assert dot(center,q(v,a))==F(2,9)
        rays.append(v)
    assert bil(dd[0],dd[1],a)==zero
    # Check over the whole segment: these are the quadratic Bernstein coefficients.
    v,w=rays
    coeffs=[q(v,a),scale(F(1,2),bil(v,w,a)),q(w,a)]
    assert all(dot(center,b)==F(2,9) for b in coeffs)
    # The mixed coefficient is POSITIVE. Subdivide at 1/2 before bounding.
    l,m,r=[b[2] for b in coeffs]
    assert m==F(2,9) and l<-4*d and r<-4*d
    split=[l,(l+m)/2,(l+2*m+r)/4,(m+r)/2,r]
    assert max(split)<-d
    for shift in range(6):
        for x in (v,w,add(v,w)):
            assert q(rot(x,shift),rot(a,shift))==q(x,a)
    print("1/h",d,"area projection",F(2,9),"mixed",m,"upper bound after bisection",max(split))
# Distinct signed chord coefficients in a block of seven sites.
D=differences(arbitrary)
s=[5,-8,3,1,7,-4]
v=tuple(sum(b*t[i] for b,t in zip(s,D)) for i in range(7))
t=zero
for i in range(6):
    t=add(t,scale(-s[i]**2,cross(arbitrary[i],arbitrary[i+1])))
    for j in range(i+1,6):
        t=add(t,scale(s[i]*s[j],cross(sub(arbitrary[i],arbitrary[i+1]),sub(arbitrary[j],arbitrary[j+1]))))
assert q(v,arbitrary)==t
print("block expansion",t)
