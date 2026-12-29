"""Verify trivalent circumdisk covering classes. Run python3 -B check.py.
Float operations suggest supporting slopes only. Every accepted comparison
uses intervals from intervals.py or exact rational arithmetic.
"""
from intervals import *
from fractions import Fraction as F
from math import atan2, sqrt as rt, pi
from itertools import combinations_with_replacement as triples
import sys
if not __debug__: raise RuntimeError("Enable assertions")

def mid(x):return (x.l+x.h)/(2*S)
def pos(x):return I(max(0,x.l),max(0,x.h))
def fr(x):return F(x.l,S)
def amin(x,y):return I(min(x.l,y.l),min(x.h,y.h))
def price(u,s):
    # N largest, s=sin^2(pi/N), including 0. x/sin x via atan.
    r=s/(1-s)
    return atan(sqrt((sq(u)+s)/(1-s)))-sqrt(sq(u)+s)*rel(r)/sqrt(1-s)/(1+sq(u))

def pricebox(u,s):
    return I(price(lo(u),lo(s)).l,price(hi(u),hi(s)).h)

def marked(n,u,s,ratio,alpha):
    # B(1)=eta-W*y where y=asin(ratio*sin x) is independent of u.
    x=PI/n
    sx=sin(x)
    y=asin(ratio*sx)
    cy=sqrt(1-sq(ratio*sx))
    cx=cos(x)
    def delta(z):
        l=sqrt(sq(z)+sq(sx))
        w=l/(sx*(1+sq(ratio*z)))
        d=atan(l/cx)
        eta=atan(ratio*l/cy)
        return (n*d+pricebox(z,s)-6*alpha+w*((n+1)*y-PI))/(n+1)-eta
    z=point((u.l+u.h)//2)
    l=sqrt(sq(u)+sq(sx))
    h=1+sq(u)
    t=1+sq(ratio*u)
    wp=u*(t-2*sq(ratio*l))/(sx*l*sq(t))
    k=rel(s/(1-s))/sqrt(1-s)
    dp=u/(sqrt(sq(u)+s)*h)*(sqrt(1-s)-k+2*k*(sq(u)+s)/h)
    derivative=(n*cx*u/(l*h)+dp+wp*((n+1)*y-PI))/(n+1)-ratio*cy*u/(l*t)
    return delta(z)+(u-z)*derivative

def cost(b,w,m):
    # b=C^{-2}, w=W/C. B(mu) and squared optimal projection.
    r=pos(1-w/m)
    if r.h>=S-b.h:return None
    x=sqrt(r/(1-b-r))
    return m*atan(x)-w*x*rel(b*sq(x)),r

def turn(b,w,m):
    L=cost(b,w,I(1)); M=cost(b,w,m)
    if M is None or L is None:return
    # B(1)-B(m) monotone by the envelope derivative, for m fixed.
    if m.l==S:return I(0),M[0],M[1]
    u=hi(b) if m.l>S else lo(b)
    v=lo(w) if m.l>S else hi(w)
    return lo(cost(u,v,I(1))[0]-cost(u,v,m)[0]),M[0],M[1]

class Label:
    def __init__(self,n,b,w,c,coef=(F(0),F(0)),red=False):
        self.n=n
        self.b=b
        self.w=w
        self.c=c # lower bound on c(0)-B(1)
        self.coef=coef
        self.red=red
        self.x=mid(b)
        self.y=mid(w)
        self.cache={}
    def at(self,num):
        if num not in self.cache:self.cache[num]=turn(self.b,self.w,point(num))
        return self.cache[num]

def loss(m,a,t,z):
    # t,z are interval projections, a=1-C^{-2}
    h=pos(I(max(t.l-z.h,z.l-t.h),max(t.h-z.l,z.h-t.l)))
    x=(t+2*z)/3
    return m*sq(h)*(2*t+z)/3/(1-sq(x))/sqrt(a-sq(x))

def coupled(x,y,num,r,s):
    if x is y:return I(0)
    a,b=1-x.b,1-y.b
    v=hull(r,s)
    if v.h>=min(a.l,b.l):return I(0)
    if r.l<=s.h and s.l<=r.h:return I(0)
    m=point(num)
    # Stationarity confines every minimizer to these enclosures.
    for _ in range(5):
        l=1/sqrt(a-v);h=1/sqrt(b-v)
        # use the convex fraction l/(l+h) on the larger w
        if x.w.l>=y.w.h:
            c=y.w+(x.w-y.w)/(1+h/l)
        else:
            c=x.w+(y.w-x.w)/(1+l/h)
        p=pos(1-c/m)
        v=I(max(v.l,p.l),min(v.h,p.h))
    return (loss(m,a,sqrt(r),sqrt(v))+loss(m,b,sqrt(s),sqrt(v)))/2

def suggest(T,joint):
    # Propose a multiplier by solving the angle sum on representative data.
    lo,hi=.6,1.38
    if joint:hi=min(hi,*[min(1.38,(x.w.l/S)/rt(max(1e-20,x.b.h/S))) for x in T])
    for x in T:hi=min(hi,x.y/max(x.x,1e-20)-1e-7)
    if hi<lo:return S
    pairs=list(zip(T,T[-1:]+T[:-1] if joint else T))
    for _ in range(20):
        m=(lo+hi)*.5
        g=0.
        for x,y in pairs:
            v=max(0.,1-(x.y+y.y)/2/m)
            if x is not y:
                for _ in range(3):
                    f=rt(max(1e-15,1-y.x-v)/max(1e-15,1-x.x-v))
                    v=max(0.,1-(x.y*f+y.y)/(1+f)/m)
            z=rt(v)
            g+=atan2(z,rt(max(0.,1-x.x-v)))+atan2(z,rt(max(0.,1-y.x-v)))
        if g<pi:lo=m
        else:hi=m
    value=round((lo+hi)*.5*10**8)-1
    return max(1,value)*(S//10**8)

def margin(T,num,joint):
    m=point(num)
    assert m>0
    terms=[x.at(num) for x in T]
    if None in terms:return None
    g=(m-1)*HALF+sum(x.c+d[0] for x,d in zip(T,terms))
    if joint and all(sq(m)*x.b<sq(x.w) for x in T):
        pay=sum(coupled(T[j],T[j-1],num,terms[j][2],terms[j-1][2]) for j in range(3))
        g+=amin(pay,point(min(max(d[1].l,0) for d in terms))/2)
    return g.l

def triple(T):
    vals=[margin(T,S,False),margin(T,suggest(T,False),False)]
    if any(x.red for x in T):
        vals.append(margin(T,suggest(T,True),True))
    if vals[0] is None:return
    return F(max(z for z in vals if z is not None),S)

def polygon(rows):
    # exact Sutherland-Hodgman clipping. Last test below is definitive.
    cap=F(1,5)
    ps=[(F(0),F(0)),(cap,F(0)),(cap,cap),(F(0),cap)]
    for a,b,c in rows:
        qs=[]
        for x,y in zip(ps,ps[1:]+ps[:1]):
            m=x[0]*a+x[1]*b+c
            n=y[0]*a+y[1]*b+c
            if m>=0:qs.append(x)
            if m*n<0:qs.append(tuple(i+(j-i)*m/(m-n) for i,j in zip(x,y)))
        if not qs:return
        ps=qs
    x,y=(sum(z[j] for z in ps)/len(ps) for j in range(2))
    if not (x>=0 and y>=0):return
    if all(a*x+b*y+c>0 for a,b,c in rows):return (x,y)

def prove(p,q,r1,r2,shift,other=11,alpha=0):
    # q=0 pools all labels of order >=r1. r2=0 means no upper limit.
    sr=I(side(r2).l,side(r1).h)
    s=[side(p),side(q) if q and q!=r1 else sr,sr]
    u,_,d=geom(s)
    ss=sr if q else I(0)
    D=pricebox(u,ss)
    if not D>0:return
    assert 0<=alpha and (not r2 or r1<=r2) and p<r1
    assert q==0 or p<=q<=r1
    if not (r1*(d[-1]-D)>0):return
    ws=1/(1+sq(u))
    rows=[];labels=[]
    alpha=I(alpha)/10**6
    target=(1+int(q==p),int(bool(q and q not in [p,r1])))
    def cons(a,b,c):rows.append((a,b,c))
    for i,n in enumerate([p,q,r1]):
        if i==1 and (q in (p,r1) or not q):continue
        b=s[i]/(s[i]+sq(u))
        if i==2:
            cons(-2*target[0],-2*target[1],fr(n*(d[i]-D)-PI+6*D))
            if q:
                labels.append(Label(n,b,ws,I(0)))
            else:
                if not (r1>=32 and u>I(35)/100 and r1*sq(u)>4*(1+sq(u))):return
                ww=1/(1+sq(u*(n-1)/n))
                labels.append(Label(n,b,I(ws.l,ww.h),I(0)))
            continue
        coef=(int(i==0),int(i==1))
        cons(n*coef[0]-2*target[0],n*coef[1]-2*target[1],fr(n*(d[i]-D)-PI+6*D))
        h=pricebox(u,s[i])
        cons(*coef,fr(h-D))
        labels.append(Label(n,b,ws,I(0),coef))
        a=shift if not i else other
        ratio=1-a*(1-sin(PI/(n+1))/sin(PI/n))/10
        v=u*ratio
        if not (ratio>0 and ratio<I(1)):return
        w=1/(1+sq(v))
        g=marked(n,u,ss,ratio,alpha)
        c=g+pricebox(v,sq(ratio)*s[i])
        coef=tuple(F(n*z,n+1) for z in coef)
        cons(-coef[0],-coef[1],fr(D-c))
        labels.append(Label(n,b,w,g,coef,True))
    base=len(labels)-1
    original=tuple([0]*target[0]+[2]*target[1]+[base]*(3-sum(target)))
    # Every higher valence, via the affine bounds at j=4 and their slopes.
    for x in labels:
        cons(4*x.coef[0]-2*target[0],4*x.coef[1]-2*target[1],fr(4*x.c+2*D))
        cons(x.coef[0]-target[0],x.coef[1]-target[1],fr(x.c+2*D))
    for inds in triples(range(len(labels)),3):
        if inds==original:continue
        T=tuple(labels[i] for i in inds)
        a,b=(sum(t.coef[i] for t in T)-target[i] for i in range(2))
        j=sum(x.red for x in T)
        cost0=triple(T)
        if cost0 is None:return
        c=cost0+fr(alpha)*(j*(j-1)//2)
        cons(a,b,c)
    return polygon(rows)

def run_family(p,q,start,step,*options):
    # q=None denotes (p,r,r), q=p denotes (p,p,r).
    out=[]
    def visit(l,h):
        ok=prove(p,l if q is None else q,l,h,*options)
        if ok:
            out.append((l,h))
            return
        assert l!=h,(p,q,l,options)
        z=(l+max(step,(l//step//2)*step) if not h else l+step*((h-l)//(2*step)+1))
        visit(l,z-step)
        visit(z,h)
    visit(start,0)
    assert out[0][0]==start and out[-1][1]==0
    assert all(x[1]+step==y[0] for x,y in zip(out,out[1:]))
    return len(out)

POOL={4:(120,34),6:(60,20),8:(48,16),10:(48,14),12:(48,14)}
LOW={4:30,6:20,8:20,10:12,12:14}
def jobs(p):
    if 4<=p<=12:
        yield p,None,(10 if p==4 else max(8,2*(p//2+1))),2,{4:28,5:19,6:16,7:16}.get(p,14)
    if p in (8,10,12):
        yield p,p,p+1,1,(19 if p==8 else 16)
    if p in POOL:
        for q in range(LOW[p],POOL[p][0],2):
            if p>=10: cfg=(14,10,300)
            if p==8: cfg=(12,11,300) if q<=22 else (14,11,0)
            if p==6: cfg=(16,10,0)
            if p==4: cfg=({30:34,32:32}.get(q,30),10,0)
            yield p,q,q+2,2,*cfg

def main():
    total=0
    for p in range(4,13):
        if p in POOL:
            q,shift=POOL[p]
            assert prove(p,0,q,0,shift),('pool',p,q)
            print('pooled',p,q,'and larger',flush=True)
            total+=1
        count=0
        for job in jobs(p):
            size=run_family(*job)
            count+=size
        print('p',p,'fixed-family boxes',count,flush=True)
        total+=count
    print('certified boxes',total,'all')

if __name__=='__main__':
    if len(sys.argv)!=1:raise SystemExit("Run without arguments")
    main()
