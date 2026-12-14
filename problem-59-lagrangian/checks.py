"""Exact and numerical sanity checks for the identities and hypotheses.
These tests are not a construction of dissipative Euler flow.
"""
from fractions import Fraction as Q
from math import pi, sin, cos, sqrt, exp
from random import Random

rng=Random(791)
def rnd():return Q(rng.randint(-100,100),rng.randint(1,101))
def poly(a,b):return sum(p*q/(i+j+1) for i,p in enumerate(a) for j,q in enumerate(b))
for it in range(160):
    v=[rnd() for _ in range(6)]
    w=[rnd() for _ in range(6)]
    B=[i*w[i] for i in range(1,6)]
    r=[p-q for p,q in zip(v,w)]
    delta=sum(v)-v[0]
    assert poly(r,B)==(r[0]**2-sum(r)**2)/2+sum(r)*delta-delta**2/2+poly([0]+v[1:],B)
print('exact endpoint polynomial integrations',it+1)

# A smooth viscous two-dimensional vortex extruded to 3D. The torus here has
# periods 2*pi. For w=theta*u, test (6) pointwise after restoring divergences.
# e=|u|^2/2. The density in (6) after transferring the derivatives of phi is
# -r.B - D_t |r|^2/2 - r.grad p - nu Delta u.w.
worst=0.
for it in range(300):
    x,y,t,nu,theta=[rng.random() for i in range(5)]
    x,y=2*pi*x,2*pi*y
    A=exp(-2*nu*t)
    u=(A*sin(x)*cos(y),-A*cos(x)*sin(y))
    conv=(A*A*sin(2*x)/2,A*A*sin(2*y)/2)
    gradp=tuple(-c for c in conv)
    acc=tuple(-2*nu*b+a for a,b in zip(conv,u))
    val=sum(-(1-theta)*b*theta*a-(1-theta)**2*b*a
            -(1-theta)*b*g+2*nu*theta*b*b for a,b,g in zip(acc,u,gradp))
    # After integration by parts, (6) represents nu*|grad u|^2
    # only with the viscous diffusion of kinetic energy restored.
    grad2=2*A**2*((cos(x)*cos(y))**2+(sin(x)*sin(y))**2)
    lapE=grad2-2*sum(a*a for a in u)
    worst=max(worst,abs(val+nu*lapE-nu*grad2))
assert worst<2e-14
print('viscous identities with energy diffusion restored',it+1)

# The nonuniform shears in filters.md. Numeric rates at t=1 and h=sqrt(nu).
for n in (16,64,256,1024,4096):
    h=1/(2*pi*n)
    assert abs((2*pi*n)**2*h*h-1)<1e-13
    err=exp(-1)*(1-exp(-h))/sqrt(2*h)
    assert err<sqrt(h)
    print("shear n",n,"rms/sqrt(h) %.7f"%err)

# Pure time data with a critical square-root spectrum. Scalar least squares
# on a fixed number of past samples, averaging over one time period.
def solve(C,g):
    H=[r[:]+[b] for r,b in zip(C,g)]
    for i,r in enumerate(H):
        p=r[i]
        assert p>1e-12
        H[i]=[v/p for v in r]
        for j in range(len(H)):
            if i!=j:H[j]=[a-H[j][i]*b for a,b in zip(H[j],H[i])]
    return [r[-1] for r in H]
def cov(x):
    return sum(2.**(-j)*cos(2*pi*(2**j*x%1))/2 for j in range(62))
for m in [1,3,6]:
    out=[]
    for j in range(6,20):
        h=2.**(-j)
        A=[[cov((r-s)*h) for s in range(m)] for r in range(m)]
        g=[cov((r+1)*h) for r in range(m)]
        c=solve(A,g)
        ratio=(cov(0)-sum(a*b for a,b in zip(c,g)))/h
        assert 0.01<ratio<20
        out.append(ratio)
    print('time signal,',m,'past samples, range of MSE/h %.6f %.6f'%(min(out),max(out)))

# Matrix symbols with a different bad band for each real 2x2 rotation block.
for theta in (.04,.08,.16,.32,.64):
    v=complex(cos(theta),sin(theta))
    z=complex(cos(theta),-sin(theta))
    assert abs((v-cos(theta))**2+sin(theta)**2)<1e-14
    assert abs(z*v-1)<1e-14
print('rotation resonance controls passed')
