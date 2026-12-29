"""Exact coefficient and interval checks and an independent nonuniform boost test."""
from fractions import Fraction as Q
from math import comb, factorial, sin, cos, pi, exp, log, sqrt

# Time-varying shear, with c = log 2. Match two pole coefficients of Delta f.
s, ch = Q(15,8), Q(17,8)
a, b = Q(15,32), Q(615,2048)
assert 4*a == s and 16*b-6*a == 2*ch*a and ch*ch-s*s==1
# Average cosh(c+d) over z in [-1,1] using d=a*(1-z^2)+b*(1-z^2)^2.
N=20
I=[Q(1)]
for j in range(1,2*N+1):
    I.append(I[-1]*Q(2*j,2*j+1))
lower=Q(0)
for j in range(N+1):
    moment=sum(comb(j,k)*a**(j-k)*b**k*I[j+k] for k in range(j+1))
    lower+=(1+Q((-1)**j,4))*moment/factorial(j)
upper=lower+Q(5,4)*(a+b)**(N+1)/factorial(N+1)/(1-(a+b)/(N+2))
def interval(l,h,d=12):
    base=10**d
    return (int(l*base),-int((-h*base)//1),base)
assert 0<1/upper<=1/lower<Q(4,5) and upper-lower<Q(1,10**19)
print("Enclosures (lower numerator, upper numerator, denominator)")
print("Mean cosh",interval(lower,upper),"unweighted energy / M",interval(1/upper,1/lower))
# A second integration by midpoints independent of the power-moment recurrence.
samples=50000
mid=0.
for j in range(samples):
    z=(j+.5)/samples
    q=1-z*z
    F=log(2)+float(a)*q+float(b)*q*q
    mid+=(exp(F)+exp(-F))/2
mid/=samples
assert abs(mid-float(lower))<2e-9
print("Direct midpoints (floating)",format(mid,'.10f'))

# Torus. Rational bisection, no floating point assumption in the enclosures.
x,y,S=Q(3,8),Q(1,8),Q(1,8)
w=(1-x*y)**2/(1+(1-x*y)**2+y*y*S+x*x*S)
assert w==Q(3721,7897)
def root(q,k):
    l,h=Q(0),max(Q(1),q)
    for i in range(78):
        m=(l+h)/2
        if m**k>q: h=m
        else: l=m
    assert l**k<=q<=h**k
    return l,h
def torus(w):
    ratio=(y*y/2+w*S/4)/(x*x/2+w*S/4)
    tl,th=root(ratio,4)
    assert y<x*tl**2 and tl<=th<1
    pl,ph=(x*tl+y/th)/2,(x*th+y/tl)/2
    D=Q(1,4)-x*y
    return root(D+ph**2,2)[0]-ph,root(D+pl**2,2)[1]-pl
L,U=torus(w)
V,W=torus(w/2)
assert 0<L<=U<V<=W and min(Q(3,4)+3*Q(1,64)-Q(3,4)-Q(1,64),Q(3,4))>0
print('Torus w and w/2',interval(L,U),interval(V,W))
print('Unit sphere fixed, boosted, reduced',Q(1,2),interval((root(Q(73),2)[0]-5)/8,(root(Q(73),2)[1]-5)/8),Q(1,2))

# Test the nonlinear observer equation on a periodic grid.
# Solve directly for the original rapidity (no balancing or Hodge solve).
# Vary input Z on links and impose zero traces with both signs.
def solve3(c,diag,rhs):
    # Tridiagonal solver for a constant sub- and superdiagonal.
    n=len(diag)
    d=diag[:]
    t=rhs[:]
    for j in range(1,n):
        m=c/d[j-1]
        d[j]-=c*m
        t[j]-=m*t[j-1]
    v=[0.]*n
    v[-1]=t[-1]/d[-1]
    for j in range(n-2,-1,-1):
        v[j]=(t[j]-c*v[j+1])/d[j]
    return v
def cyclic(c,d,r):
    # Subtract the rank-one correction for the periodic link.
    g=-d[0]
    t=d[:]
    t[0]-=g
    t[-1]-=c*c/g
    h=solve3(c,t,[g]+[0.]*(len(d)-2)+[c])
    y=solve3(c,t,r)
    fact=(y[0]+c*y[-1]/g)/(1+h[0]+c*h[-1]/g)
    return [a-fact*b for a,b in zip(y,h)]
def check(n):
    s=2*pi/n
    z=[i*s for i in range(n)]
    X=[sin(2*t) if j%(n//4) else 0. for j,t in enumerate(z)]
    Y=[cos(t) if j%(n//2)!=n//4 else 0. for j,t in enumerate(z)]
    C=[.2*cos(3*t) for t in z]
    D=[.3*sin(t) for t in z]
    Z=[.31+.03*sin(2*t) for t in z]
    boost=[.6+.8*cos(t)+.3*sin(4*t) for t in z]
    def one(B):
        f=[0.]*n
        I=range(n)
        x,y,r,t=([data[j]*exp(sign*B[j]) for j in I] for data,sign in [(X,1),(Y,-1),(C,1),(D,-1)])
        Z0=[Z[j]+(B[(j+1)%n]-B[j])/s for j in I]
        ww=[(1-x[j]*y[j])**2/(1+(1-x[j]*y[j])**2+(y[j]*r[j])**2+(x[j]*t[j])**2) for j in I]
        A=[.5*x[j]**2+.25*ww[j]*r[j]**2 for j in I]
        H=[.5*y[j]**2+.25*ww[j]*t[j]**2 for j in I]
        for _ in range(40):
            ap=[A[j]*exp(2*f[j]) for j in I]
            bp=[H[j]*exp(-2*f[j]) for j in I]
            E=[Z0[j]+(f[(j+1)%n]-f[j])/s for j in I]
            R=[(E[j-1]-E[j])/s+ap[j]-bp[j] for j in I]
            if max(map(abs,R))<5e-11:
                break
            step=cyclic(-1/s**2,[2/s**2+2*(ap[j]+bp[j]) for j in I],R)
            f=[f[j]-step[j] for j in I]
        else:
            raise AssertionError("nonlinear iteration")
        assert abs(sum(ap)-sum(bp))<n*1e-10
        return E+[v[j]*exp(p*f[j]) for v,p in [(x,1),(y,-1),(r,1),(t,-1)] for j in I],f
    U,u=one([0.]*n)
    V,v=one(boost)
    d=max(abs(a-b) for a,b in zip(U,V))
    b=max(abs(u[j]-v[j]-boost[j]) for j in range(n))
    assert max(d,b)<1e-9
    return max(d,b)
defects=[check(n) for n in [16,32,64,128,256]]
print('Two independent frame inputs, periodic grids 16..256, max error < 1e-9',max(defects)<1e-9)

# Bound for the derivative of a concentrated one-sided profile.
# e^{-k} (1 + cos(kz)/2) times one null form. After balancing against 1
# the oscillatory amplitude is O(exp(-k/2)) for all fixed derivatives.
assert all(k**3*exp(-k/2)<1e-6 for k in [60,80,100])
# Quadrature for the angular determinant and a second derivation for a dipole.
# Use the six Cartesian poles with exact
# isotropic second moments. Hyperbolic functions use rational exp(f).
from itertools import product
axes=[(j,d) for j in range(3) for d in [-1,1]]
def gram(values):
    s=sum((q+1/q)/2 for q in values)/6
    v=[(values[2*j+1]-1/values[2*j+1]-values[2*j]+1/values[2*j])/12 for j in range(3)]
    det=s*s-sum(t*t for t in v)
    assert det>=1+Q(4,3)*(s-1)
    return det
count=0
for values in product([Q(1,4),Q(1,1),Q(3,2)],repeat=6):
    det=gram(values)
    direct=0
    for i,(k,x) in enumerate(axes):
        for j,(l,y) in enumerate(axes):
            u=values[i]*values[j]
            v=values[i]/values[j]
            z=x*y*(k==l)
            direct+=((1-z)*(u+1/u)+(1+z)*(v+1/v))/144
    assert det==direct
    count+=1
assert gram([Q(2)]*6)==Q(25,16)
# The first coefficient of det D - 1 on a sphere, normalized by <f^2>.
assert (2*Q(1,6)-Q(1,3)**2)/Q(1,3)==Q(2,3)
print('Exact Gram determinants, two methods',count,'constant exp(f)=2',Q(25,16),'dipole coefficient',Q(2,3))
# Shear suppression even if the incoming derivative grows.
def weight(x,y,s,t):
    c=(1-x*y)**2
    return c/(1+c+y*y*s+x*x*t)
for k in range(2,70):
    x,y,s,t=Q(1),Q(k-1,k),Q(1,k*k),Q(k**8)
    w=weight(x,y,s,t)
    assert w*t<=Q(1,k*k) and w*s<=Q(1,(k-1)**2)
    for h in [Q(1,k**3),Q(k,3),Q(1)]:
        assert weight(x*h,y/h,s*h*h,t/(h*h))==w
    assert t/4>k
print('Weighted shear and gauge invariance at 68 scales passed')
print("Checks passed")
