"""Adversarial diagnostics, not a PDE proof. Python 3.10+, ordinary floating point.
Use true compressive chords of f(p,v)=(-v,-p+p^2/2) and map them
to mixed-derivative-free coordinates. No fit to a quadratic model in those
coordinates. Two trackers interact internally. Their superposition gives
additional crossings at which the comparison fluxes change.
"""
from math import sqrt, isfinite
from random import Random
from dataclasses import dataclass
from bisect import bisect_right
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("assertions required")

def state(z):
    p,v=z
    return ((p+v)/(2+p/2),(v-p)/(2+p/2))

def flux(z):
    p,v=z
    a,b=state(z)
    return (-(p+v)/2+p*p/4+v*a/4,(v-p)/2+p*p/4+v*b/4)

def coord(z,k):
    p,v=z
    c=sqrt(1-p)
    g=2*p*(1+c+c*c)/(3*(1+c))
    return (v+(1-2*k)*g)/2

def chord(p,q,k):
    return (2*k-1)*sqrt(1-(p+q)/2)

def speed(u,v,k):
    return chord(u[0],v[0],k)*(1+u[0]/4)+u[1]/4

def go(u,k,amount):
    p,v=u
    q=p+(2*k-1)*amount
    return (q, v-chord(p,q,k)*(q-p))

def middle(u,v):
    p,a=u
    q,b=v
    m=(p+q+b-a)/2
    for _ in range(8):
        err=a-chord(p,m,0)*(m-p)-(b+chord(m,q,1)*(q-m))
        m-=err/(2*sqrt(1-m))
    y=a-chord(p,m,0)*(m-p)
    assert abs(y-(b+chord(m,q,1)*(q-m)))<4e-16
    return (m,y)

def virtual(u,v):
    m=middle(u,v)
    x,y,z=map(state,(u,m,v))
    return ((y[0]-x[0],z[1]-y[1]),(speed(u,m,0),speed(m,v,1)))

def verify_chord(u,v,k):
    s=speed(u,v,k)
    assert abs(speed(v,u,k)-s)<2e-15
    assert coord(v,k)<coord(u,k) and speed(v,v,k)<s<speed(u,u,k)
    for i in range(2):
        assert abs(flux(v)[i]-flux(u)[i]-s*(state(v)[i]-state(u)[i]))<6e-16
    return s

@dataclass
class Front:
    k:int
    u:tuple
    v:tuple
    t:float
    x:float
    def __post_init__(self):
        self.s=verify_chord(self.u,self.v,self.k)
        self.a=coord(self.u,self.k)-coord(self.v,self.k)
    def at(self,t):
        return self.x+(t-self.t)*self.s

def meet(p,q):
    if abs(p.s-q.s)<1e-15: return float("inf")
    return (q.at(0)-p.at(0))/(p.s-q.s)

END=.2
class Tracker:
    def __init__(self,spec,w):
        live=[]
        self.left=w
        for k,amount,x in spec:
            y=go(w,k,amount)
            live.append(Front(k,w,y,0.,x))
            w=y
        self.right=w
        self.pieces=[]
        self.times=[0.]
        self.history=[tuple(live)]
        self.vertex=0.
        while True:
            t,i=min((meet(p,q),i) for i,(p,q) in enumerate(zip(live,live[1:]))
                    if p.s>q.s)
            if t>=END:break
            assert t>self.times[-1]+1e-14
            p,q=live[i:i+2]
            assert (p.k,q.k)==(1,0)
            self.pieces.extend(((p,t),(q,t)))
            m=middle(p.u,q.v)
            x=p.at(t)
            r=Front(0,p.u,m,t,x)
            s=Front(1,m,q.v,t,x)
            # Diagnostic for the cubic vertex budget used in B2.
            rel=(abs(p.a-s.a)+abs(q.a-r.a))/(p.a*q.a*(p.a+q.a))
            self.vertex=max(self.vertex,rel)
            live[i:i+2]=[r,s]
            self.times.append(t)
            self.history.append(tuple(live))
        self.pieces.extend((p,END) for p in live)
        self.events=len(self.times)-1
        assert all(abs(p.at(0))<.4 and abs(p.at(END))<.4 for p,t in self.pieces)
    def snapshot(self,t):
        return self.history[bisect_right(self.times,t)-1]
    def trace(self,t,x):
        w=self.left
        for p in self.snapshot(t):
            if p.at(t)>x:break
            w=p.v
        return w

def pn(vals):
    # Positive and negative disjoint increments of a piecewise linear function.
    best=0.
    for sign in (-1,1):
        values=[sign*w for w in vals]
        dp=[0.]*len(values)
        for n in range(1,len(values)):
            old=dp
            dp=[0.]
            enter=-values[0]
            for i in range(1,len(values)):
                dp.append(max(dp[-1],values[i]+enter))
                enter=max(enter,old[i]-values[i])
            best=max(best,dp[-1]/sqrt(n))
    return best

def slice_data(p,q,t):
    grid=sorted([-.6,.6]+[w.at(t) for tracker in (p,q) for w in tracker.snapshot(t)])
    mass=0.
    horizontal=[0.,0.]
    prim=[[0.],[0.]]
    for x,y in zip(grid,grid[1:]):
        u,v=p.trace(t,(x+y)/2),q.trace(t,(x+y)/2)
        mass+=(y-x)*sum(map(abs,virtual(u,v)[0]))
        for i in range(2):
            a,b=state(u)[i],state(v)[i]
            horizontal[i]+=(y-x)*(b*b-a*a)/2
            prim[i].append(prim[i][-1]+(y-x)*(b-a))
    return mass,horizontal,max(pn(w) for w in prim)

def analyze(p,q,rad):
    m0,h0,p0=slice_data(p,q,0.)
    m1,h1,p1=slice_data(p,q,END)
    assert min(m0,p0)>0
    incoming=outgoing=0.
    signed=[0.,0.]
    turnover=weighted=cost_other=cost_own=0.
    switches=cuts=0
    for a,b,owner in ((p,q,1),(q,p,-1)):
        for w,t_end in a.pieces:
            k=w.k
            ts=[w.t,t_end]
            for g,tg in b.pieces:
                t=meet(w,g)
                if max(g.t,w.t)<t<min(t_end,tg):ts.append(t)
            ts.sort()
            cuts+=len(ts)-2
            for start,end in zip(ts,ts[1:]):
                t=(start+end)/2
                dt=end-start
                z=b.trace(t,w.at(t))
                u0,v0=(w.u,z) if owner==1 else (z,w.u)
                u1,v1=(w.v,z) if owner==1 else (z,w.v)
                m,f=virtual(u0,v0)
                n,g=virtual(u1,v1)
                l=f[k]-w.s
                d=g[k]-w.s
                x,y=owner*m[k],owner*n[k]
                changes=abs(max(y,0)*d-max(x,0)*l)+abs(max(-y,0)*d-max(-x,0)*l)
                weighted+=w.a*changes*dt
                if x*y<=0:
                    switches+=1
                    assert abs(changes-abs(x*l)-abs(y*d))<1e-15
                for i in range(2):
                    L=f[i]-w.s
                    D=g[i]-w.s
                    for sign in (-1,1):
                        jump=D*max(sign*n[i],0.)-L*max(sign*m[i],0.)
                        incoming+=max(jump,0.)*dt
                        outgoing+=max(-jump,0.)*dt
                    amount=dt*w.a*(abs(L*m[i])+abs(D*n[i]))
                    if k==i:cost_own+=amount
                    else:cost_other+=amount
                    def normal(u,v):
                        a,b=state(u)[i],state(v)[i]
                        return (a+b)/2*(flux(v)[i]-flux(u)[i]-w.s*(b-a))
                    jump=normal(u1,v1)-normal(u0,v0)
                    signed[i]+=dt*jump
                    turnover+=dt*abs(jump)
    # Integrate independently on the outside of the rectangle.
    residual=0.
    for i in range(2):
        def j(u,v):return (state(u)[i]+state(v)[i])/2*(flux(v)[i]-flux(u)[i])
        residual=max(residual,abs(signed[i]-h1[i]+h0[i]-
            END*(j(p.right,q.right)-j(p.left,q.left))))
    def transport(u,v):
        m,f=virtual(u,v)
        return sum(abs(x)*z for x,z in zip(m,f))
    balance=abs(incoming-outgoing-m1+m0-
                END*(transport(p.right,q.right)-transport(p.left,q.left)))
    assert balance<2e-13*rad and residual<2e-13*rad*rad,(balance,residual)
    assert weighted<=max(w.a for tracker in (p,q) for w,_ in tracker.pieces)*(incoming+outgoing)+1e-16
    assert cuts%2==0
    return [p.events+q.events,cuts//2,switches], [balance/rad,residual/(rad*rad),cost_other/m0,
                cost_own/(rad*m0),turnover/(rad*m0),p1/p0]

def data(n,rad,seed,close,narrow):
    rng=Random(seed)
    width=2.1*rad if narrow else .044
    initial=(.18*rad,.63*rad)
    shift=rad/n*(1e-4 if close else .25)
    p,q=[],[]
    for k in (1,0):
        for j in range(n):
            pos=(1-2*k)*.083+width*((j+.5+.05*rng.uniform(-1,1))/n-.5)
            a=rad/n*rng.uniform(.37,.58)
            p.append((k,a,pos))
            if close:
                q.append((k,a,pos+shift*rng.uniform(-1,1)))
            else:
                q.append((k,rad/n*rng.uniform(.37,.58),pos+shift*rng.uniform(-1,1)))
    other=initial if close else (initial[0]+shift,initial[1]-shift/2)
    return Tracker(p,initial),Tracker(q,other)

def main():
    # Exact negative control at a stationary Burgers shock compared to zero.
    x=Q(-1,19)
    y=-x
    l,d=y/2,x/2
    assert x*l+y*d<0<abs(x*l)+abs(y*d)
    assert abs(x*l)+abs(y*d)==x*l+y*d+2*(abs(x*l)+abs(y*d))
    totals=[0,0,0]
    worst=[0.]*6
    cases=0
    for n in (2,5,9,13):
        for radius in (.015,.0015,.00015):
            for close in (False,True):
                for narrow in (False,True):
                    p,q=data(n,radius,3000+n+int(narrow),close,narrow)
                    assert p.events==q.events==n*n
                    a,b=analyze(p,q,radius)
                    totals=[x+y for x,y in zip(totals,a)]
                    worst=[max(x,y) for x,y in zip(worst,b)]
                    assert all(isfinite(w) for w in b)
                    cases+=1
    print("Sign-loss negative control confirmed exactly")
    print("Paired shock solutions",cases,"internal collisions, crossings, switching sides",*totals)
    print("Largest scaled balance defects for sign parts and circulation",*(f"{x:.4g}" for x in worst[:2]))
    print("Max of X/D0, Y/(r D0), variation/(r D0), fixed-window P ratio",*(f"{x:.6g}" for x in worst[2:]))
    print("Finite diagnostics only. Window [-.6,.6] has explicit side fluxes.")
if __name__=="__main__":main()
