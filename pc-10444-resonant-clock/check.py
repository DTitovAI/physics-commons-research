from math import sin, cos, pi, sqrt, tan
# Ball l=0, a=1. Use the distance to an odd half-pi to avoid large arguments.
for k in (9,25,65,129):
    n=k**4
    eps=n**(-1.5)
    dt=8/(pi*n*n)
    b0=sqrt(3)*(1-eps/2)
    modes=[]
    for h in range(1,k+1,2):
        p=pi*n*h/2
        lo,hi=0.,2/p
        for _ in range(60):
            s=(lo+hi)/2
            if (p-s)*tan(s)<1: lo=s
            else: hi=s
        s=hi
        assert abs((p-s)*tan(s)-1)<1e-14
        phase_err=2*p*s-s*s
        assert 1<phase_err<4
        t=(p-s)*eps/2
        amp=cos(s+t)*(1 if (n*h)%4==1 else -1)*sin(t)/t/sqrt(.5-sin(2*s)/(4*(p-s)))
        modes.append((amp,phase_err))
    S=sum(b*b for b,g in modes)
    norm=b0/sqrt(S)
    cancellation=b0-sum((b0*b/S)*b for b,g in modes)
    resid=sqrt(sum((b0*b/S*2*sin(dt*g/2)/dt)**2 for b,g in modes))
    assert abs(cancellation)<1e-13 and resid<4*norm
    assert min(abs(b) for b,g in modes)>1.3
    print('ball',n,len(modes),'norm %.8f defect/dt %.8f zero %.2g'%(norm,resid,cancellation))
# Direct root and layer checks for both parities, with a larger mode set.
def j(l,x):
    u=sin(x)/x
    if l==0: return u
    v=(u-cos(x))/x
    for t in range(1,l):
        u,v=v,(2*t+1)*v/x-u
    return v

def root(l,p):
    def derivative(x):
        return l*j(l,x)/x-j(l+1,x)
    left,right=p-.25,p+.25
    assert derivative(left)*derivative(right)<0
    for _ in range(75):
        mid=(left+right)/2
        if derivative(left)*derivative(mid)<=0:
            right=mid
        else: left=mid
    return (left+right)/2

for l in range(4):
    for n in (65,257,1025,4097):
        eps=n**(-1.5)
        dt=8/(pi*n*n)
        hs=range(1+l%2,int(.5/(n*eps))+1,2)
        modes=[]
        for h in hs:
            assert (n*h-l-1)%2==0
            p=pi*n*h/2
            x=root(l,p)
            assert x*eps<.8 and abs(l*j(l,x)/x-j(l+1,x))<1.e-12
            norm=abs(j(l,x))*sqrt((1-l*(l+1)/x**2)/2)
            def avg(m):
                rr=(1-eps*(i+.5)/m for i in range(m))
                return sum(r*j(l,x*r) for r in rr)/(m*norm)
            b=avg(256)
            assert abs(b-avg(128))<3.e-6 and abs(b)>1.2
            phase=(p-x)*(p+x)
            assert abs(phase)<20
            modes.append((b,phase))
        S=sum(b*b for b,g in modes)
        z=1/sqrt(S)
        residual=sqrt(sum((b/S*2*sin(dt*g/2)/dt)**2 for b,g in modes))
        assert abs(1-sum(b*b/S for b,g in modes))<1.e-13 and residual<20*z
        assert z<4*sqrt(n*eps)
        print('angular',l,'n',n,'M',len(modes),'norm',round(z,6),'defect/dt',round(residual,6))
