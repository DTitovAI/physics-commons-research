"""Stress signs, tangent derivatives, reflection and winding tests. No topology oracle."""
from fractions import Fraction as R
from itertools import product
from math import cos,sin,gcd,pi
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def mul(t,x):return tuple(t*a for a in x)
def plus(x,y):return sub(x,mul(-1,y))
def J(x):return x[:-1]+(-x[-1],)
def Q(x):return dot(x,J(x))
def refl(v,N):return sub(v,mul(2*dot(v,N)/Q(N),J(N)))
def sphere(t):
    return ((1-t*t)/(1+t*t),0,2*t/(1+t*t))
num=0
for i in range(1,42):
    N=sphere(R(i,100))
    f=Q(N)
    if f<=0:continue
    Z=sub(J(N),mul(f,N))
    assert dot(Z,N)==0 and 2*dot(Z,J(N))==2*(1-f*f)>0
    for j in range(-5,6):
        t=R(j,6)
        v=((1+t*t)/(1-t*t),0,2*t/(1-t*t))
        assert Q(v)==1
        if dot(v,N)<=0:continue
        w=refl(v,N)
        assert Q(w)==1 and dot(plus(v,w),N)==0 and refl(w,N)==v
        for a,b in [(1,1),(1,2),(3,7)]:
            # Common tangential part, positive incoming and negative outgoing normal components.
            V=mul(a,v)
            T=sub(V,mul(dot(V,N)/f,J(N)))
            assert dot(T,N)==0
            # Check the signed squared relation without radicals.
            u2=(a*a-Q(T))/f
            w2=(b*b-Q(T))/f
            assert (u2-w2)*f==a*a-b*b and w2>=u2>0
        num+=1
print("exact reflection and signed-jump checks",num)
# Non-horizontal test of the Euclidean support identity and a near-null normal.
N=sphere(R(41421,100000))
assert 0<Q(N)<R(1,10000)
Z=sub(J(N),mul(Q(N),N))
for y in [(-1,0,0),(0,1,0),(0,-1,0),sphere(R(-1,3))]:
    c=sub(N,y)
    if Q(c)>R(1,100):
        assert dot(J(c),Z)==dot(N,c)-Q(N)*dot(J(N),c)>0
print("near-null tangent identity OK")
tests=0
for n in range(3,41):
    prim=0
    for k in range(1,(n-1)//2+1):
        X=[(cos(2*pi*i*k/n),sin(2*pi*i*k/n),0) for i in range(n)]
        edges=[sub(X[(i+1)%n],x) for i,x in enumerate(X)]
        L=sum(Q(e)**.5 for e in edges)
        vel=[mul(1/Q(e)**.5,e) for e in edges]
        jumps=[sub(vel[i-1],v) for i,v in enumerate(vel)]
        assert abs(sum(dot(J(j),x) for j,x in zip(jumps,X))-L)<1e-9
        for i,x in enumerate(X):
            assert max(map(abs,sub(refl(vel[i-1],x),vel[i])))<1e-10
        word=tuple(i*k%n for i in range(n))
        period=next(s for s in range(1,n+1) if word==word[s:]+word[:s])
        assert period==n//gcd(n,k)
        if period==n:prim+=2
        tests+=1
    assert prim==sum(gcd(n,k)==1 for k in range(1,n))
print("regular spherical chambers",tests,"totient count OK")
# Spot-check the projection estimate with nonzero negative components.
pts=[((1-y*y)**.5*cos(t),(1-y*y)**.5*sin(t),y)
     for t in (0,.6,2.8,5.9) for y in (-.707,-.5,.1,.65)]
def unit(x):return mul(1/dot(x[:2],x[:2])**.5,x[:2])
for x,y in product(pts,repeat=2):
    z=sub(unit(x),unit(y))
    assert Q(sub(x,y))<=dot(z,z)+1e-12
print("round projection pairs",len(pts)**2)
