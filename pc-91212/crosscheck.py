"""Independent phase-loss and endpoint checks. Standard Python only."""
from math import sin,cos,pi,sqrt
from random import Random
from fractions import Fraction as F
assert __debug__
rng=Random(8831)
def rotate(A,i,j,phi):
    a,b=A[i],A[j]
    c,s=cos(phi),sin(phi)
    A[i]=[c*x+s*y for x,y in zip(a,b)]
    A[j]=[-s*x+c*y for x,y in zip(a,b)]
def det(a):
    if len(a)==1:return a[0][0]
    return sum(x*(-1)**i*det([r[:i]+r[i+1:] for r in a[1:]]) for i,x in enumerate(a[0]))
def unitary(m):
    a=[[complex(i==j) for j in range(m)] for i in range(m)]
    for _ in range(m*5):
        i,j=rng.sample(range(m),2)
        rotate(a,i,j,rng.random()*pi)
        v=pi*rng.random()
        a[i]=[x*complex(cos(v),sin(v)) for x in a[i]]
    return a
pencils=0
for m in (2,4,6):
    for _ in range(15):
        U=unitary(m)
        def D(x):return det([[(z*complex(cos(x),-sin(x))).imag for z in r[:-1]] for r in U[1:]])
        l,r=0.,pi
        assert abs(D(l)+D(r))<1e-11
        for j in range(60):
            t=(l+r)/2
            if D(l)*D(t)<=0:r=t
            else:l=t
        assert abs(D((l+r)/2))<1e-10
        pencils+=1
print("even phase pencils with residual below 1e-10",pencils)
# Odd size: the two dark rows below have a projected pencil with
# no zero. This diagnoses a limitation of the phase trick.
r=1/sqrt(2)
odd=[[r,-1j*r,0],[.5,.5j,r],[.5j,-.5,-1j*r]]
for i,u in enumerate(odd):
    for j,w in enumerate(odd):
        assert abs(sum(x*y.conjugate() for x,y in zip(u,w))-(i==j))<1e-12
U=odd
assert all(abs(abs(D(i*pi/120))-.25)<1e-12 for i in range(120))
print("odd obstruction: sampled absolute determinant 1/4")
cnt=0
for m in (3,4,5,7):
    for _ in range(250):
        U=unitary(m)
        nu=1+rng.random()
        z=rng.random()
        a,b=nu/(nu+z),nu*z/(1+nu*z)
        y=U[0]
        sq=abs(sum(t*t for t in y))
        imag=sum(x.imag**2 for row in U[1:] for x in row)
        assert imag+1e-12>=(1-sq)/2
        # Compute raw atom term for the full unitary, then the
        # replacement term from the bright diagonal and mean trace.
        A=[a]+[1.]*(m-1)
        B=[b]+[0.]*(m-1)
        old=sum(A[i]**2*z.real**2+B[i]**2*z.imag**2 for row in U for i,z in enumerate(row))
        x=sum(A[i]*z.real**2+B[i]*z.imag**2 for i,z in enumerate(y))
        trace=sum((A[i]+B[i])*abs(z)**2 for i,z in enumerate(y))
        # Algebraically remove the cancellation near nu=1.
        new=m-1+trace*x-a*b*abs(y[0])**2
        assert new+1e-11>=old
        cnt+=1
print("direct atom replacements",cnt)
# Exact grid for scalar endpoint inequality with a >= b.
for i in range(1,25):
    nu=1+F(i,24)
    for j in range(25):
        z=F(j,24)
        a,b=nu/(nu+z),nu*z/(1+nu*z)
        t=a+b-1
        assert t*b+t*t/4<=1-a*a
print("rational scalar tests",600)
