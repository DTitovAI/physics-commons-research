"""Separate verification using Python-FLINT 0.9.0 (Arb)."""
import sys
from math import comb
import flint
from flint import arb as R,ctx
assert __debug__
ctx.prec=150
pi=R.pi()
one=R(1)
root3=R(3).sqrt()
def model(t,v):
    # x=cos(pi/n), y=cos(pi/q); solve 2*delta_r+delta_s=pi/2.
    X=(pi*t).cos()**2
    Y=(pi*v).cos()**2
    L=2*X/(4*X-Y).sqrt()
    return (L*L-1).sqrt()
def cval(t,u):
    T=pi*t
    return T.cos()/(1+(T.sin()/u)**2).sqrt()
def area(n,s):
    # lower/upper prices, full areas, corner angles from inradius
    C=(1+(s/(pi/n).tan())**2/(1+s*s)).sqrt()
    def f(m):
        x=C*(pi/m).sin()
        if x>1:return R(300)
        return (pi-2*x.acos())*m-2*pi
    return (f(n)-f(n+1),f(n-1)-f(n))
def d(c,u):return (u/c).atan()
series=[R(comb(2*j,j)) / (4**j*(2*j+1)) for j in range(12)]
def X(c,u):
    t=d(c,u).sin()
    e=(1-c*c)*t*t
    if e>one/16:
        h=e.sqrt()
        return t*(h.asin()/h)
    assert abs(e)<one/8
    v=R(0)
    for coeff in series[::-1]:v=v*e+coeff
    return t*(v+R(0).union(abs(e).upper()**12*8/7))
def certify(a,b,k):
    if not 0<a<b:return False
    m=a*((3*b+a)/(b+3*a)).sqrt()
    z=(a*b).sqrt()
    v=[a/root3,a/(1+2*a/b).sqrt(),b/(1+2*b/a).sqrt(),b/root3]
    if not v[1]<a<m<z or not v[2]<m:return False
    def coeff(i):
        return [(3-i)*X(a,v[i]),i*X(b,v[i])]
    left,right=coeff(k)
    def intercept(j):
        s,t=coeff(j)
        if not abs(s*right-left*t)>0:return None
        return (pi/2)*(right-t)/(s*right-left*t)
    l,h=intercept(k-1),intercept(k+1)
    if l is None or h is None:return False
    P=(l+h)/2
    Q=(pi/2-left*P)/right
    if not 0<P<Q<(1+a*a).sqrt():return False
    for i in set(range(4))-{k}:
        g,t=coeff(i)
        if not P*g+Q*t<pi/2:return False
    def da(u):return 1-P*X(a,u)/d(a,u)
    def db(u):return 1-Q*X(b,u)/d(b,u)
    if not (da(v[1])>0 and db(z)>0 and da(m)+db(m)>0 and
            da(z)<1-P/(1+a*a).sqrt()):return False
    # Check the residual inequality directly by subdividing the fraction of
    # pi available to the small type. Use monotonicity on each interval.
    def piece(i,lo,hi,loss,depth):
        small=da(lo)
        big=db(lo)
        if big>0:return True
        bsum=2*i*d(b,hi)
        rem=pi-bsum
        if loss==1:rem=2*pi-4*d(a,hi)-bsum
        if loss==2:rem=3*pi-6*(d(a,hi)+d(b,hi))
        if rem>0 and small>0 and small*rem+big*bsum>0:return True
        if depth==0:return False
        mid=(lo+hi)/2
        return piece(i,lo,mid,loss,depth-1) and piece(i,mid,hi,loss,depth-1)
    for i,t,T in [(1,a,m),(2,m,z)]:
        if not P*X(a,v[i])*(1+v[i]**2).sqrt()>Q*d(a,v[i]):
            if i==k or not piece(i,v[i],t,0,8):return False
        if not piece(i,t,T,i,8):return False
    return True
print("python-flint",flint.__version__,"precision",ctx.prec)
tot=[0,0]
for p in range(3,32):
    n=2*p
    for q in range(4,64):
        if (p-2)*(q-2)<=4 or n>=32 and q>=32:continue
        t,w=one/n,one/q
        s=model(t,w)
        f,g=area(n,s)
        h,j=area(q,s)
        ok=f<j and h<g and h<j and f<g
        tot[int(not ok)]+=1
        if not ok:
            a,b=cval(t,s),cval(w,s)
            assert certify(a,b,1) if n<q else certify(b,a,2),(n,q)
print("finite pairs, areas and angles",tot)
tot=[0,0]
for first,counts in [(True,range(6,32,2)),(False,range(4,32))]:
    for n in counts:
        t=one/n
        def verify(u,v,depth):
            # L increases with both cosines, c increases with u_* and with order.
            low,high=[model(t,x) if first else model(x,t) for x in (v,u)]
            s=low.union(high)
            if n>=12:
                f,g=area(n,s)
                ok=s>one*2/5 and f<2*(s-s.atan())<g
            else:
                a=cval(t,low).union(cval(t,high))
                b=cval(v,low).union(cval(u,high))
                ok=certify(a,b,1 if first else 2)
            if ok:
                tot[int(n<12)]+=1
                return
            assert depth>0,(n,first,u,v)
            mid=(u+v)/2
            verify(u,mid,depth-1)
            verify(mid,v,depth-1)
        verify(R(0),one/64,26)
print("closed intervals, areas and angles",tot)
print("PASS")

