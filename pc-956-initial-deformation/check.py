"""Rational block checks and two shear diagnostics. Python 3.9+, standard library."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
if not __debug__: raise RuntimeError("Assertions required")

# Eulerian double Riesz term, transverse block, characteristic identities.
def matvec(T,u):
    return (T[0]*u[0]+T[1]*u[1],T[2]*u[0]+T[3]*u[1])
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def outer(x,y):return tuple(a*b for a in x for b in y)
def proj(x,u):
    s=dot(x,u)
    return tuple(a-s*b for a,b in zip(x,u))
def tr(x):return x[0],x[2],x[1],x[3]
count=0
for h in range(-12,13):
    for j in range(1,10):
        n=(F(h*h-j*j,h*h+j*j),F(2*h*j,h*h+j*j))
        assert dot(n,n)==1
        T=(F(h,4),F(1,j),F(1,j),F(j-h,7))
        p=dot(matvec(T,n),n)
        L=(T[0]-p,T[1],T[2],T[3]-p)
        u=matvec(T,n)
        Pi=outer(proj(u,n),n)
        assert matvec(Pi,n)==matvec(L,n)
        H=outer((F(j,5),F(h,3)),n)
        assert proj(matvec(tr(H),n),n)==(0,0)
        assert tr(Pi)[0]+tr(Pi)[3]==0
        count+=1
print('Rational pressure and gradient projection tests',count)

regimes=set()
count=0
for a in map(F,('1/37','1/6','1','3','5','90')):
    for r in map(F,('1/5','1','2')):
        for q in map(F,('1/3','1','4','17/3')):
            disc=(a+r)**2-4*a*(r+q)
            regimes.add((disc>0)-(disc<0))
            z,v=F(-3,7),F(11,5)
            zp,vp=-a*z-a*q*v,z-r*v
            assert zp-r*vp+(a+r)*vp+a*(q+r)*v==0
            assert 2*z*zp+2*a*q*v*vp==-2*a*z*z-2*a*q*r*v*v
            assert 4*a/(a+r)**2<=1/r
            d=r+q
            x=d+d*q/a
            assert x*x-(a+r)*x+a*d==d*q*(r+2*q+q*d/a)/a
            count+=1
assert regimes=={-1,0,1}
print('Response identities in all three damping regimes',count)

# Fixed inertia m/L^2 -> m by repetition on cells of side 1/L.
for L in [1,5,101]:
    m=F(4,9)
    assert m/L==L*(m/L**2)
    assert F(1,L)*L**2==L
    assert F(1,L)*L==1
print('Cell scaling passed')

# Independent exact-mode comparison with the two-time approximation.
# Fix l=q=r=1, t=1/2. This is an amplitude ratio for a single shear.
with localcontext() as ctx:
    ctx.prec=60
    ctx.Emin=-1000000
    one=D(1)
    two=D(2)
    target=two*(-one).exp()
    print('a, a*(v-v_approx), target 2/e =',format(target,'.10f'))
    for a in map(D,('100','1000','10000','100000')):
        gap=((a+one)**2-8*a).sqrt()
        slow=4*a/(a+one+gap)
        fast=a+one-slow
        v=a*((-slow/two).exp()-(-fast/two).exp())/gap
        va=(-one).exp()-(-a/two).exp()
        scaled=a*(v-va)
        assert abs(scaled-target)<8/a
        print(a,format(scaled,'.10f'))

# Strong-load check independent of the error argument in loads.md.
# Use dimensionless fast time x=lambda*t/m, delta=m/lambda=1/K^2,
# l=q=r=1, z=Z/lambda, v=C12/K. Then
# z'=-z-delta*K*v and v'=(1/K+exp(-delta*x))*z-delta*v.
def shear(K):
    K=D(K)
    delta=1/K**2
    alpha=delta*K
    def rhs(x,z,v):
        return -z-alpha*v, (1/K+(-delta*x).exp())*z-delta*v
    n=512
    step=one/n
    x,z,v=D(0),D(1),D(0)
    for _ in range(n):
        a,b=rhs(x,z,v)
        c,d=rhs(x+step/2,z+step*a/2,v+step*b/2)
        e,f=rhs(x+step/2,z+step*c/2,v+step*d/2)
        g,h=rhs(x+step,z+step*e,v+step*f)
        z+=step*(a+2*c+2*e+g)/6
        v+=step*(b+2*d+2*f+h)/6
        x+=step
    slow=(1+K)*(-2*delta-K*(1-(-delta).exp())).exp()
    approx=(-one).exp()-delta*slow
    return (z-approx)/alpha
print('K, scaled fast-time discrepancy at x=1, numerical RK4 check')
with localcontext() as ctx:
    ctx.prec=45
    for K in (16,64,256,1024,4096):
        y=shear(K)
        assert abs(y-target)<D(2)/K
        print(K,format(y,'.8f'))
