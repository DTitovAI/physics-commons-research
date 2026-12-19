"""Interval bounds in the all-length coefficient proof. Requires python-flint 0.8.0."""
from math import comb,factorial
from flint import arb as R, arb_poly, arb_series as S, ctx
ctx.prec=300
M=112
ctx.cap=M+4
r=1+(1/R(1).exp()).lambertw()
assert R('1.278')<r<R('1.279')
# Normalized variable y=z/r. Series 0 through M-1 with analytic tails.
p=S([2*r**i/(factorial(i)*(i+2)) for i in range(M)])
F=1/p-S([0,0,r*r/4])
k=F/S([1,-1])-1
J=S([-(((-1)**i+1-2*i)*(r/2)**i)/(2*factorial(i)*(2*i-1)) for i in range(M)])
G=S([(((-1)**i-1+2*(i+2))*(r/2)**i)/(8*factorial(i+2)*(2*i+3)) for i in range(M)])
a=(J+4*F*G)**2
def trunc(s):
    return [s[i] for i in range(M)]
F,k,a=map(trunc,(F,k,a))
# Bounds for binomial derivative norms on the unit disk. For j<=16 the
# geometric tail has successive ratios <= 3/5.
def tail(j,C):
    assert 0<=j<=16
    return R(3*C*comb(M,j))/2**M
def norms(p,C,n):
    return [sum(comb(i,j)*p[i].abs_upper() for i in range(j,M))+tail(j,C) for j in range(n+1)]
def jet(p,C,x,n):
    # Taylor coefficients at a real point in this box, through n.
    q=arb_poly(p)(arb_poly([x,1]))
    return [q[j]+R(0,tail(j,C)) for j in range(n+1)]
def invnorm(c0,t,ns):
    assert c0-t>0
    a=[1/(c0-t)]
    for j in range(1,len(ns)):
        a.append(a[0]*sum(ns[i]*a[j-i] for i in range(1,j+1)))
    return a
def mul(l,m,n):
    return [sum(l[j]*m[i-j] for j in range(i+1)) for i in range(n+1)]
def least(a,b):
    return a if a.upper()<b.upper() else b
def DD(ns,x):
    return [least(ns[i+1],ns[i]/(1-x)) if x<1 else ns[i+1] for i in range(len(ns)-1)]
def Dnorm(f,yF,invW,x):
    d=DD(f,x)
    q=mul(d,invW,len(d)-1)
    return mul(yF,[(i+1)*q[i+1] for i in range(len(d)-1)],len(d)-2)
def normtest(x,s,u,n=7):
    # nonnegative inputs enclose upper bounds for x, s, u
    b=1+s*kn[0]
    ns=[b]+[s*t for t in kn[1:]]
    ig=invnorm(R(1),s*kn[0],ns)
    gg=mul(kn,ig,2*n)
    ff=[R(1),R(1)]+[s*v.abs_upper() for v in F[2:]]
    yfn=norms([R(0)]+ff[:-1],128,2*n)
    # Nonconstant coefficients of W=-V/(y-x), V=(1-u)F_s+u*y*F_s'.
    # Use absolute coefficients of V at degrees >=2, then divide once.
    vn=norms([R(0),R(0)]+[(1+(i-1)*u)*ff[i] for i in range(2,M)],64,2*n)
    # For the tail, V has an additional factor <= i+1. Enlarge accordingly.
    vn=[v+tail(j,64*3*M) for j,v in enumerate(vn)]
    wn=DD(vn,x)
    t=R(0)
    H=R(1)
    for i in range(2,M):
        t+=(1+(i-1)*u)*ff[i]*H
        H=1+x*H
    t+=tail(2,1024)
    tailW=t
    c0=1-s*(1+F[1])
    # Higher terms in the constant of W start positive at i=2 and 3.
    # At all x in [0,1], the negative tail is dominated by the quadratic term.
    assert -F[2]>sum((i+1)*F[i].abs_upper() for i in range(4,M))+tail(1,256)
    assert F[3]<0
    inv=invnorm(c0,tailW,wn)
    aa=an[:2*n+1]
    for j in range(n):
        gg=Dnorm(gg,yfn,inv,x)
        aa=Dnorm(aa,yfn,inv,x)
    return gg[0],aa[0]
kn=norms(k,64,16)
an=norms(a,100000000,16)
assert kn[0]<R('.211')

def box(i,n):return R(R(2*i+1)/(2*n), R(1)/(2*n))
def extend(q):return [S([q[j],(j+1)*q[j+1],comb(j+2,2)*q[j+2]],prec=3) for j in range(len(q)-2)]
def div(l,m,n):
    ans=[]
    for i in range(n+1):
        ans.append((l[i]-sum(ans[j]*m[i-j] for j in range(i)))/m[0])
    return ans
def step(l,yf,w):
    # V/(y-x) has Taylor coefficients w. Df=yF d/dy ((f-f(x))/V).
    q=div(l[1:],w,len(l)-2)
    return mul(yf,[(i+1)*q[i+1] for i in range(len(l)-2)],len(l)-3)
def smooth(x,s,f,kj,aj):
    # Nested jets in y-x (list) and in the base point x (series).
    X=S([x,1],prec=3)
    ff=[s*a for a in extend(f[:8])]
    ff[0]=1-X+s*(extend(f[:8])[0]-1+X)
    ff[1]=s*(extend(f[:8])[1]+1)-1
    u=ff[0]/(ff[0]-X*ff[1])
    rho=ff[0]/(2*ff[0]-X*ff[1])
    assert rho[1]<0
    def dd(z):return 2*(z[2]-z[1]*rho[2]/rho[1])/rho[1]**2
    den=[(1+u*j)*ff[j+1]+u*X*(j+2)*ff[j+2] for j in range(4)]
    yf=[X*ff[i]+(ff[i-1] if i else 0) for i in range(3)]
    kk=extend(kj[:7])
    base=[s*y for y in kk]
    base[0]+=1
    g=div(kk,base,4)
    gg=step(g,yf,den)
    g2=step(gg,yf,den)
    l1=-g[0]-u*gg[0]
    l2=-(1+u)*(gg[0]+u*g2[0])
    if s.is_exact() and s==1:
        aa=extend(aj[:5])
        first=step(aa,yf,den)[0]
        return dd(aa[0].log()),dd((1+u)*first/aa[0])
    return dd(l1),dd(l2)
def values(x,s,f,kj,aj,terminal):
    m=16
    y=S([x,1],prec=m)
    ff=1-y+s*(S(f,prec=m)-1+y)
    u=ff[0]/(ff[0]-x*ff[1])
    wf=(1-u)*ff+u*y*ff.derivative()
    ww=S([wf[i] for i in range(1,15)],prec=14)
    g=S(kj,prec=14)
    g=S(aj,prec=14) if terminal else g/(1+s*g)
    v=[g[0]]
    for i in range(6):
        q=S([g[j] for j in range(1,g.prec)],prec=g.prec-1)
        g=y*ff*(q/ww).derivative()
        v.append(g[0])
    assert g.prec>=2 and len(v)==7
    return u,v
def sums(n=64,t=32,cut=2048):
    data={}
    limits={'reciprocal curvature':R(14)/5,'g b2':10,'g c2':193,'g rem':36,'a b2':29,'a c2':42,'a rem':1}
    def bound(name,val):
        val=val.abs_upper()
        assert val<limits[name],(name,val)
        if name not in data or val>data[name]:
            data[name]=val
    for i in range(n):
        x=box(i,n)
        f=jet(F,64,x,15)
        kj=jet(k,64,x,15)
        aj=jet(a,100000000,x,15)
        assert -f[1]>0 and -f[2]>0
        den= -f[1]*(f[0]-x*f[1])
        val=(2*f[0]-x*f[1])**3*(-2*f[2])/(den*(den-2*x*f[2]*f[0]))
        assert val>0
        bound('reciprocal curvature',1/val)
        for terminal in (False,True):
            for j in range(1 if terminal else t):
                s=R(1) if terminal else box(j,t)
                be,ce=smooth(x,s,f,kj,aj)
                u,z=values(x,s,f,kj,aj,terminal)
                u=least(u.abs_upper(),R(1))
                tag='a' if terminal else 'g'
                bound(tag+' b2',be)
                bound(tag+' c2',ce)
                dg,da=normtest(R(i+1)/n,R(1),u)
                scale=(1+u)/cut
                high=sum(z[h].abs_upper()*scale**(h-3) for h in range(3,7))
                if not terminal:
                    rem=(1+u)**2*(z[2].abs_upper()+(u+scale)*(high+2*dg*scale**4))
                else:
                    assert z[0]>1
                    rem=(1+u)**2*(z[2].abs_upper()+scale*(high+2*da*scale**4))/z[0]
                    T=(1+u)*z[1].abs_upper()/z[0]+rem/cut
                    assert T/cut<R('0.01')
                    rem+=T*T
                bound(tag+' rem',rem)
    assert set(data)==set(limits)
    for k0,v in data.items():print(k0,'below', '14/5' if k0=='reciprocal curvature' else limits[k0])
    assert R(5)/14-R(39+4*38)/cut-R(235)/cut**2>R(1)/4
    assert 20*(2335725-2226064)<2226064
    print('Uniform m times second difference exceeds 1/4 for m >=',cut)
    return data
if __name__=='__main__':
 sums()
