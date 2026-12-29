"""Finite second check. Get witnesses from check.py and re-evaluate on Arb.
No interval primitives, angle cost or pair bound from the main proof are used
in the evaluation. This is an internal cross-check, not an external review.
"""
import flint
from flint import arb as R, ctx
import itertools
import check as gen
ctx.prec=205
pi=R.pi()
H=pi/2
assert __debug__
def real(q):
    return R(int(q.numerator))/int(q.denominator)
def geometry(ns):
    l,h=R(1),R(5)/4
    for _ in range(157):
        m=(l+h)/2
        v=sum(((pi/n).cos()/m).asin() for n in ns)
        if v>pi:l=m
        elif v<pi:h=m
        else:raise ValueError('undecided')
    t=l.union(h).acosh()
    def get(n):
        x=pi/n
        d=H-(x.cos()/t.cosh()).asin()
        r=(t.tanh()/x.tan()).asinh()
        c=r.cosh()*t.cosh()
        return c,d
    return t,{n:get(n) for n in ns}
# P = (cosh R, W, c, red, label)
def potential(theta,P,mu):
    return mu*theta-P[1]*(theta.tan()/P[0]).atan()
def optimal(P,mu):
    c,w=P[:2]
    if w>mu*c:return R(0),R(0)
    assert w*c>mu and w<mu*c
    x=((mu*c-w)/(w*c*c-mu*c)).sqrt()*c
    theta=x.atan()
    return potential(theta,P,mu),theta.sin()*(1-1/(c*c)).sqrt()
def fixed(P,mu,z):
    a=(1-1/(P[0]*P[0])).sqrt()
    return potential((z/a).asin(),P,mu)
def charge(a,b,mu,K):
    # On every subinterval each function is bounded by the endpoint
    # closest to its own maximizer. Equal mixed weights give zero.
    A,x=optimal(a,mu)
    B,y=optimal(b,mu)
    if y<x:a,b=b,a;A,B=B,A;x,y=y,x
    if not x<y or y>=(1-1/(a[0]*a[0])).sqrt():return R(0)
    width=(y-x)/K
    values=[(A+B-fixed(a,mu,x+j*width)-fixed(b,mu,x+(j+1)*width))/2 for j in range(K)]
    return min(v.lower() for v in values)
def witness(args):
    selected={}
    saved=gen.triple
    def record(T):
        key=tuple((i.n,i.red) for i in T)
        M=[gen.S,gen.suggest(T,False)]
        if any(i.red for i in T):M.append(gen.suggest(T,True))
        selected[key]=M
        return saved(T)
    gen.triple=record
    try:point=gen.prove(*args)
    finally:gen.triple=saved
    assert point,args
    return tuple(map(real,point)),selected
def verify(args,ns):
    (s,t),nums=witness(args)
    p,q,l,h,shift,other,rate=args
    half,data=geometry(ns)
    alpha=R(rate)/10**6
    u=half.sinh()
    D=(half.tanh().asin()-half.tanh()/half.cosh()) if q==0 else data[ns[-1]][1]-data[ns[-1]][0]*pi/ns[-1]/half.cosh()**2
    mu={n:(s if n==p else t if n==q and n<ns[-1] else R(0)) for n in ns}
    total=sum(mu[n] for n in ns)
    allP=[]
    for n in sorted(data):
        c,d=data[n]
        assert n*(d+mu[n])-pi-(n-6)*D>2*total
        W=c/half.cosh()**2
        const=d+mu[n]-W*pi/n
        if n==p or n==q and n<ns[-1]:
            assert const>D
            allP.append((c,W,const,False,n))
            a=R(shift if n==p else other)/10
            short=u*(1-a+a*(pi/(n+1)).sin()/(pi/n).sin())
            W=c/(1+short**2)
            const=(n*(d+mu[n])+D-6*alpha-pi*W)/(n+1)
            assert const<D
            allP.append((c,W,const,True,n))
        elif q:
            assert (const-D).contains(0)
            allP.append((c,W,const,False,l))
        else:
            assert const>D
            allP.append((c,W,const,False,l))
            z=(pi/(n+1)).sin()/(pi/n).sin()*u
            W=c/(1+z*z)
            d1=(c*(pi/(n+1)).tan()).atan()
            const=d1-W*pi/(n+1)
            assert (n+1)*d1-n*d<D and const<D
            allP.append((c,W,const,False,l))
    for P in allP:
        g=P[2]-optimal(P,R(1))[0]
        assert 4*g+2*D>2*total and g+2*D>total
    coupled=checked=0
    top=tuple((n if q or n==p else l,False) for n in ns)
    for T in itertools.combinations_with_replacement(allP,3):
        key=tuple((P[4],P[3]) for P in T)
        if key==top:
            assert (sum(P[2]-optimal(P,R(1))[0] for P in T)-total).contains(0)
            continue
        checked+=1
        j=sum(P[3] for P in T)
        ok=False
        for a,num in enumerate(nums[key]):
            v=R(num)/gen.S
            if any(P[1]*P[0]<=v for P in T):continue
            opt=[optimal(P,v)[0] for P in T]
            balance=sum(P[2] for P in T)-total-sum(opt)+(v-1)*H+alpha*(j*(j-1)//2)
            if balance>0:ok=True;break
            if a==2 and all(P[1]>v for P in T) and balance+min(w.lower() for w in opt)/2>0:
                for k in [16,64,256,1024]:
                    if balance+sum(charge(T[i],T[i-1],v,k) for i in range(3))>0:
                        ok=True;coupled+=1;break
        assert ok,(ns,key)
    return checked,coupled

def main():
    cnt=vertices=joints=0
    for p in range(4,13):
        for job in gen.jobs(p):
            _,q,r,step,shift,*opt=job
            other,alpha=opt or [11,0]
            for n in (r,100000):
                ns=p,q or n,n
                args=p,q or n,n,n,shift,other,alpha
                j,k=verify(args,ns)
                cnt+=1;vertices+=j;joints+=k
        if p in gen.POOL:
            low,shift=gen.POOL[p]
            for q,n in [(low,low+2),(low,10**6),(100000,100002)]:
                j,k=verify((p,0,low,0,shift,11,0),(p,q,n))
                cnt+=1;vertices+=j;joints+=k
    print('Arb',flint.__version__,'profiles',cnt,'non-target triples',vertices,'shared-projection tests needed',joints)

if __name__=='__main__':main()
