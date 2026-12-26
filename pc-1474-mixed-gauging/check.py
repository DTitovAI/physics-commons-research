"""Independent tests in derivative coordinates. Gaussian integers, no division."""
from itertools import product
from math import comb
from random import Random

# Variables x,y. At a point, mixed phase jets through order three.
O=(0,0)
X,Y=(1,0),(0,1)
XX,XY,YY=(2,0),(1,1),(0,2)
A=sorted((a for a in product(range(4),repeat=2) if sum(a)<=3),key=sum)
def subs(a):
    for i in range(a[0]+1):
        for j in range(a[1]+1):
            yield (i,j),(a[0]-i,a[1]-j),comb(a[0],i)*comb(a[1],j)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(f,g):
    return {a:sum(c*f[b]*g[k] for b,k,c in subs(a)) for a in A}

def phase(a):
    # exponential of i alpha with alpha(0)=0 by differentiating exp
    u={O:1}
    for h in A[1:]:
        e=X if h[0] else Y
        m=(h[0]-e[0],h[1]-e[1])
        u[h]=1j*sum(c*a[add(k,e)]*u[b] for b,k,c in subs(m))
    return u

def data(a):
    # D, xy, yy, xD, yD, y(xy), y(yy), D=y-xx
    return (a[Y]-a[XX],a[XY],a[YY],a[XY]-a[(3,0)],
            a[YY]-a[(2,1)],a[(1,2)],a[(0,3)])

def lift(g):
    a,b,c,d,e,f,h=g
    return {O:0,X:0,Y:0,XX:-a,XY:b,YY:c,
            (3,0):b-d,(2,1):c-e,(1,2):f,(0,3):h}

def dress(p,g):return mul(p,phase({k:-v for k,v in lift(g).items()}))

def blocks(p,g):
    z=p[O]
    return (z*p[Y]-z*p[XX]+p[X]**2-1j*g[0]*z**2,
            z*p[XY]-p[X]*p[Y]-1j*g[1]*z**2,
            z*p[YY]-p[Y]**2-1j*g[2]*z**2)

def readings(p,g):
    w=p[O].conjugate()
    rho=(w*p[O]).real
    dx=2*(w*p[X]).real
    jx,jy=(w*p[X]).imag,(w*p[Y]).imag
    L=rho*jy+2*dx*jx-rho**2*g[0]
    div=dx*jx+rho*(w*p[XX]).imag
    assert L-div==(w*w*blocks(p,g)[0]).imag
    return L,rho,dx

rng=Random(1474)
def small():return rng.randrange(-3,4)
for i in range(160):
    p={a:complex(small(),small()) for a in A}
    if i%2==0:p[O]=0
    a={h:small() for h in A}
    a[O]=0
    g=tuple(small() for _ in range(7))
    gp=tuple(x+y for x,y in zip(g,data(a)))
    rot=(1,1j,-1,-1j)[(i//2)%4]
    pp={h:rot*v for h,v in mul(phase(a),p).items()}
    assert blocks(pp,gp)==tuple(rot**2*x for x in blocks(p,g))
    rem={h:a[h]-lift(data(a))[h] for h in A}
    assert not any(data(rem))
    expected=mul(phase(rem),dress(p,g))
    assert dress(pp,gp)=={h:rot*v for h,v in expected.items()}
    L,r,dx=readings(p,g)
    assert readings(pp,gp)[0]-L==2*r*dx*a[X]+r*r*a[XX]
    # All Gaussian integer intermediates use small inputs and at most cubic phase jets.
    assert max(abs(v) for v in expected.values())<10**8
print('160 mixed gauge transformations through order 3, including 80 forced amplitude zeros')
print('Three covariants, source lift and exact finite divergence checked')
# Ungauged finite variation is nonzero for a genuine global mixed shift.
p=dict.fromkeys(A,0);p[O]=1
a=dict.fromkeys(A,0);a[Y]=a[XX]=1
g=(0,)*7
assert data(a)==g and readings(mul(phase(a),p),g)[0]-readings(p,g)[0]==1
assert a[Y]!=0 and a[XX]!=0
# Paired phase extension: change is d_y((theta-chi)*alpha_y).
for b,c,u,v,w,G in product(range(-2,3),repeat=6):
    L=lambda B,C,H: B*B-C*C+2*w*H
    assert L(b+u,c+u,G+v)-L(b,c,G)==2*((b-c)*u+w*v)
print('Nonzero global boundary variation and 15625 paired-phase identities checked')
print('PASS')
