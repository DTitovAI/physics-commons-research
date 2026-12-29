"""Optional independent finite tests with Python-FLINT 0.9.0 / Arb.
For selected profiles the vertex test includes a continuum of distances.
It does not replace the unbounded-order proof in check.py."""
import flint
from flint import arb as R,ctx
from itertools import combinations,combinations_with_replacement
assert __debug__
ctx.prec=240
pi=R.pi()
def f(x):return 1/(1+x*x).sqrt()
def model(ns):
    x=[pi/n for n in ns]
    cs=[y.cos() for y in x]
    l,h=R(1),R(5)/4
    for _ in range(198):
        m=(l+h)/2
        z=sum((b/m).asin() for b in cs)
        if z>pi:l=m
        elif z<pi:h=m
        else:raise ArithmeticError(ns)
    t=l.union(h).acosh()
    r=[(t.tanh()/y.tan()).asinh() for y in x]
    return x,r,t.sinh()

def test(ns):
    x,r,U=model(ns)
    a=[z.tanh() for z in r]
    c=[z.cosh() for z in r]
    def d(i,v):return (v/a[i]).atan()
    def psi(i,v):return c[i]*((v/a[i])*f(v)/c[i]).atan()
    D=[d(i,U) for i in range(3)]
    e=(D[0]-D[1])*(D[0]-D[1])*U*3/1000
    y=[pi/6+z for z in (2*e,-e,-e)]
    X=[b*t for b,t in zip(c,x)]
    dp=[(2*z).sin() for z in D]
    def solve(m):return [(y[i]+m*(D[i]-pi/6))/X[i] for i in range(3)]
    def residual(m):return sum(t*(w*f(U)-m) for t,w in zip(dp,solve(m)))
    z=residual(0)
    W=solve(z/(z-residual(1)))
    assert all(w>0 for w in W),(ns,W)
    assert (sum(b*t for b,t in zip(W,X))-pi/2).contains(0)
    inds=[ns.index(n) for n in sorted(set(ns))]
    floor={}
    for i,j in combinations_with_replacement(inds,2):
        l,h=R(0),R(2)
        # Directly bracket the angle sum at a possible donor.
        for _ in range(56):
            m=(h+l)/2
            if d(i,m)+d(j,m)+2*d(0,m)<pi:l=m
            else:h=m
        floor[i,j]=l
        assert W[i]*f(l)<1 and W[j]*f(l)<1
    def H(i,v):return W[i]*psi(i,v)/d(i,v)
    end=R(7)/8
    assert all(H(i,end)<1 for i in inds)
    crit=0
    for t in combinations_with_replacement(inds,3):
        v=(sum(a[i] for i in t)/(a[t[0]]*a[t[1]]*a[t[2]]))**(-1)
        v=v.sqrt()
        assert (sum(d(i,v) for i in t)-pi/2).contains(0)
        if tuple(ns[i] for i in t)!=ns:
            assert sum(W[i]*psi(i,v) for i in t)<pi/2,(ns,t)
            crit+=1
        else:assert (U-v).contains(0)
        pairs=list(combinations(t,2))
        def rate(i,z):return a[i]/(a[i]**2+z**2)
        def certify(lo,hi,depth):
            assert depth<22,(ns,t,lo,hi)
            height={i:H(i,lo).upper() for i in set(t)}
            if all(height[i]<1 for i in t):return 1
            capacity={i:d(i,hi) for i in inds}
            def cases():
                for mask in range(7):
                    room=pi
                    line=[]
                    skip=False
                    for pos,pair in enumerate(pairs):
                        if mask & (1<<pos):
                            b=floor[pair]
                            if hi<b:skip=True; break
                            room-=2*capacity[0]+sum(capacity[i] for i in pair)-pi
                            for i in pair:line.append((W[i]*f(b),capacity[i]))
                        else:
                            for i in pair:line.append((height[i],capacity[i]))
                    if skip or all(z<1 for z,k in line):continue
                    if not mask:
                        m=min(H(i,hi).lower() for i in t)
                        if m<=1:
                            # Upper estimate after separating positive and negative derivatives.
                            if sum((W[i]*f(v)-m)*rate(i,v.union(hi)) for i in t)<0:continue
                    def passes(m):
                        if m>1:return False
                        return sum(max(R(0),(q-m).upper())*k for q,k in line)<(1-m)*room
                    if not any(passes(q.upper()) for q,k in line):return False
                return True
            if cases():return 1
            middle=(lo+hi)/2
            return certify(lo,middle,depth+1)+certify(middle,hi,depth+1)
        leaves=certify(v.lower(),end,0)
        assert leaves>=1
    return crit

def cover():
    # A test of the limit of the boundary estimate, using integer order 10^5.
    n=100000
    x,r,u=model((12,12,n))
    C=(r[0].cosh()/f(u))
    B=(r[2].cosh()/f(u))
    def Y(z,u):return (z*u.tan()).atan()
    d=Y(C,pi/12)
    b=Y(B,pi/n)
    e=Y(C,pi/13)
    m=b-pi/n*B/((pi/n).cos()**2+(B*(pi/n).sin())**2)
    per=(13*e-12*d-m)/13
    # Two changed small faces and one unchanged small face. Saturate both small targets.
    y=pi/2-2*e
    lam=C/((pi/12).cos()**2+(C*(pi/12).sin())**2)
    loss=d-y+lam*((y.tan()/C).atan()-pi/12)
    assert R(9)/100000<per and 0<loss<R(8)/100000
    print('Local limitation (12,12,100000) passed')
if __name__=='__main__':
    cases=set()
    for p in (4,6,8,10):
        for q,n in combinations(sorted({p+2,p+4,p+6,14,18,20,24,40,94,210,1000,1000000,1000002}),2):
            if p*q*n>2*(p*q+q*n+p*n):cases.add((p,q,n))
    for p in range(4,12):
        for q in (10,16,64,100000):
            if q>p and p*q>2*(q+2*p):cases.add((p,q,q))
    for p in (6,8,10):
        for n in (p+1,20,101,100000):cases.add((p,p,n))
    print('Packing profiles',len(cases),'strict contact tests',sum(test(ns) for ns in sorted(cases)))
    cover()
    print('Arb spot checks passed')

