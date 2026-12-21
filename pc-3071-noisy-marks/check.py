"""Finite checks of the noisy jump transport identities. Python standard library."""
from math import log, atanh
from fractions import Fraction as F

def g(z):
    return 2*z*atanh(z)
def gp(z):
    return 2*(atanh(z)+z/(1-z*z))
def root(fn, a, b):
    assert fn(a)<=0<=fn(b)
    for _ in range(90):
        m=(a+b)/2
        if fn(m)<0:
            a=m
        else:
            b=m
    return (a+b)/2
def u(t):
    return root(lambda z:gp(z)-t,0,1-1.e-13)
def dual(t):
    z=u(t)
    return t*z-g(z)
def H(p):
    return -p*log(p)-(1-p)*log(1-p)
def verify(q,r):
    delta,s=(q-r)/2,1-(q+r)/2
    L=root(lambda t:(dual(t)-dual(s*t))/t-delta,1.e-4,400)
    z1,z2=u(s*L),u(L)
    d1,d2=delta+s*z1,z2
    assert delta<d1<d2<1 and z1<d1
    d=(d1+d2)/2
    assert abs((g(z1)+g(z2))/2-L*d+dual(L))<1.e-11
    assert g(d)>(g(z1)+g(z2))/2
    assert (d-delta)>=s or g((d-delta)/s)>(g(z1)+g(z2))/2
    # Independent enumeration of the four decision rules.
    worst=-1.e10
    for t in (L/3,L,2*L):
        support=max(dual(t),t*delta+dual(s*t))
        for j in range(-999,1000):
            z=j/1000
            x,y=(1+z)/2,(1-z)/2
            profits=[]
            for alarm,other in [(0,0),(1,0),(0,1),(1,1)]:
                cancelled_down=r*alarm+(1-r)*other
                cancelled_up=q*alarm+(1-q)*other
                progress=x*(1-cancelled_down)-y*(1-cancelled_up)
                profits.append(t*progress-g(z))
            worst=max(worst,max(profits)-support)
    assert worst<1.e-10
    eps=.1
    A=(.5-eps)/d
    outputs=[]
    for seq in [(1,2),(2,1)]:
        p=.5
        cost=heat=info=0.
        for mode in seq:
            z,v=(z1,d1) if mode==1 else (z2,d2)
            end=p-v*A/2
            entropy_drop=H(p)-H(end)
            # Integrate log(rate ratio) and the change due to the feedback drift.
            cost+=g(z)*A/2
            heat+=g(z)*A/2+z/v*entropy_drop
            info+=(1-z/v)*entropy_drop
            p=end
        assert abs(p-eps)<1.e-12
        assert abs(H(p)-H(.5)+heat+info-cost)<1.e-12
        outputs.append(heat)
    assert outputs[0]>outputs[1]
    print("q=%.2f r=%.2f L=%.9f d1=%.9f d2=%.9f"%(q,r,L,d1,d2))
    print("midpoint d=%.9f A=%.9f Sigma=%.9f betaQ in [%.9f,%.9f]"%(d,A,cost,outputs[1],outputs[0]))

def polygon():
    # Two opposite bare channels respond to one of two shared marks.
    # Build a joint law on four labels, test changing registers and the finite cycle.
    a=F(2)
    traffic=[(0,1,F(3,10),F(1,10)),(1,3,F(1,5),F(2,5)),(3,2,F(1,10),F(1,10))]
    flip=(2,3,0,1)
    ini=[F(1,4)]*4
    p=ini[:]
    N=100
    activity=interventions=duration=F(0)
    for _ in range(N):
        for i,j,x,y in traffic:
            dt=(x+y)/(a*N)
            duration+=dt
            vx,vy=x/(N*dt),y/(N*dt)
            assert vx+vy==a
            for src,dst,v,prob in [(i,j,vx,F(1,3)),(j,i,vy,F(2,3))]:
                p[src]-=v*dt
                p[dst]+=v*(1-prob)*dt
                p[flip[dst]]+=v*prob*dt
                activity+=v*dt
                interventions+=v*prob*dt
            assert min(p)>0 and sum(p)==1
    assert activity==F(6,5) and duration==F(3,5)
    assert interventions==F(3,5)
    print("Joint-state schedule:",*[str(x) for x in p],"interventions",interventions)

for sensor in [(.8,.2),(.95,.01),(.55,.45),(.7,.4)]:
    verify(*sensor)
polygon()
