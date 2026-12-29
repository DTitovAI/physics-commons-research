"""Exact tests for the dimensionless response. No external packages."""
from fractions import Fraction as Q
from itertools import product
if not __debug__:
    raise RuntimeError("Use assertions")
one=Q(1)

def gate(s,u,v):
    if u<=v:
        return u
    d=u-v
    w=v*((u+v-2*s)/(u+v+2*s))**2
    return u-d*d/(d+w)

def h(s,x):
    return (s*s+(x-s)*abs(x-s))/2

def f(s,u,v):
    return h(s,gate(s,u,v))

def old(t):
    return t*(1+abs(1-t))/2

def grid():
    count=0
    for i,j,k in product(range(10),range(-3,12),range(12)):
        s,u,v=Q(i,6),Q(j,6),Q(k,6)
        x=gate(s,u,v)
        assert min(u,v)<=x<=u
        if u>v:
            assert x<=2*v
        y=f(s,u,v)
        assert (y>0)==(min(u,v)>0)
        assert (y==0)==(min(u,v)==0)
        assert f(3*s,3*u,3*v)==9*y
        for ds,du,dv in [(one/13,0,0),(0,one/17,0),(0,0,one/19)]:
            assert abs(y-f(s+ds,u+du,v+dv))<=29*2*(ds+du+dv)
        count+=1
    print("Grid incl. negative, zero and tied readings:",count)

def spheres():
    count=0
    for i in range(1,49):
        t=Q(i,8)
        b=(t-1/t)/2
        s=(t+1/t)/2
        for j in range(-16,17):
            k=s*j/16
            u=s-k
            v=s-abs(k)
            assert s*s==1+b*b
            assert gate(s,u,v)==v
            assert f(s,u,v)==(1+b*b-k*k)/2
            # Both principal minors of 2 R^2 A*A - v^2 I.
            for n in range(1,13):
                c=2*n*n-1+k*k+b*b-v*v
                a,d=c+2*k*b,c-2*k*b
                det=a*d-4*k*k*n*n
                assert a>=0 and d>=0 and det>=0 and (det==0)==(n==1)
            count+=1
    print("Round blocks, both signs, 12 frequencies:",count)
    assert f(one,one,one)==Q(1,2)
    assert f(one,Q(1,2),Q(1,2))==Q(3,8)
    assert f(one,2*one,Q(0))==0
    assert f(Q(3),Q(3),Q(3))==Q(9,2)
    # Constant boost with k=1/2 at rest, varying exp(f).
    k=Q(1,2)
    for i in range(1,20):
        t=Q(i,4)
        K=k*(t+1/t)/2
        B=k*(t-1/t)/2
        assert (1+B*B-K*K)/2==Q(3,8)
    print("Unit equator: trial scalar",old(one),"new",f(one,one,one))

def switches():
    # Illustrative frequency only. The proof works for all sufficiently close metrics.
    lam=Q(101,100)
    for j in (10,14,20):
        e=one/2**j
        a=(old(one)-old(one+e))/e
        b=(old(one-e)-old(one))/e
        assert b-a==1
        c=(f(lam,one,2*one)-f(lam,one+e,2*one))/e
        d=(f(lam,one-e,2*one)-f(lam,one,2*one))/e
        assert abs(c-d)==e and (c+d)/2==1-lam
        # Unsmoothed residual upper bound has a corner.
        s,x=one,Q(5,4)
        assert h(s,x)>h(s,x-e)
        assert 0<x-gate(s,x,x-e)<=72*e*e
        assert gate(s,x,x+e)==x
    s,v=one,one/2
    assert f(s,v,v)==f(s,2-v,v)==Q(3,8)
    assert f(s,Q(3,4),v)==Q(13524,34969)>Q(3,8)
    print("Slopes, second switch and nonmonotonicity checks passed")

def ball():
    for i in range(226):
        v=Q(i,100)
        w=1-v/3
        k=1-v
        a=2/w
        b=(2-v)/w**2
        rho,pr,pt=2*a+b,-b,-a
        assert rho>max(abs(pr),abs(pt))
        assert (rho+pr)*w*w==4*w and (rho+pt)*w*w==4-5*v/3
        assert v*(3-Q(25,6)*v+Q(7,6)*v*v)==rho*v*w*w*k/2
        if v==2:
            assert rho==12 and k==-1 and f(one,1-k,Q(0))==0
        if v==Q(9,4):
            assert Q(3,8)*(1-k*k)/2==-Q(27,256)
    print("Strict static ball checks: 226")

if __name__=="__main__":
    grid()
    spheres()
    switches()
    ball()
