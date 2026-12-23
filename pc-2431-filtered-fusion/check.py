"""Manufactured tests for the coefficients and the local balance. Python 3 + NumPy."""
import numpy as np

def scalar():
    # H = |a-b|^beta |c-d|^beta. S is its mixed derivative part only.
    # Finite signed point filters for testing algebra at separated outer slots.
    beta=2/3
    xi=2-beta
    const=2*beta
    norm=np.linalg.norm
    def D(x):
        return norm(x)**xi*((1+xi)*np.eye(2)-xi*np.outer(x,x)/norm(x)**2)
    def derivatives(x):
        y=norm(x)
        return (y**beta,beta*x*y**(beta-2),
                beta*y**(beta-2)*(np.eye(2)+(beta-2)*np.outer(x,x)/y**2))
    def eval_pair(a,b,c,d):
        v,dv,hv=derivatives(a-b)
        w,dw,hw=derivatives(c-d)
        S=-dv@(D(a-c)-D(a-d)-D(b-c)+D(b-d))@dw
        M=w*np.sum(D(a-b)*hv)+v*np.sum(D(c-d)*hw)+S
        return np.array([v*w,M-S,S])
    v=np.zeros(2)
    b=np.array([.7,.1])
    z=np.array([-.3,-.4])
    for symmetric in (False,True):
        c=np.array([[2.,.4],[2.,-.4]])
        d=np.array([[-3.,0.],[-4.,0. if symmetric else .1]])
        def test(u,v):
            return sum((-1)**(i+j)*eval_pair(u,v,c[i],d[j])
                       for i in range(2) for j in range(2))
        recovered=(test(v,b)+test(v,z)-test(b,z))[1]
        outer=sum((-1)**(i+j)*norm(c[i]-d[j])**beta
                  for i in range(2) for j in range(2))
        assert abs(recovered-const*outer)<1.e-12
        assert (abs(outer)<1.e-12 if symmetric else abs(outer)>1.e-5)
        for s in (.3,.05,.001):
            ang=np.arange(32)*np.pi/16
            values=np.array([test(t,-t) for t in
                             .5*s*np.stack((np.cos(ang),np.sin(ang)),axis=1)])
            assert abs(values[:,0].mean()/s**beta-recovered/const)<1.e-11
        print("pair test", "cancels" if symmetric else "survives",
              "coefficient %.10g"%(-outer/2))
    print("separated identity, spherical coefficient and cancellation: PASS")

def balance(n,boost):
    # Two-dimensional periodic manufactured solution, with time averaging.
    # Discrete symmetric spatial averages commute with all spectral derivatives.
    freq=np.fft.fftfreq(n,1/n)
    k=np.array(np.meshgrid(freq,freq,indexing='ij'))
    x,y=2*np.pi*np.indices((n,n))/n
    k2=(k*k).sum(0)
    def op(a,m):
        return np.fft.ifft2(np.fft.fft2(a)*m).real
    def dx(a,i):return op(a,1j*k[i])
    def lap(a):return op(a,-k2)
    def dot(a,b):return (a*b).sum(0)
    def div(a):return dx(a[0],0)+dx(a[1],1)
    def grad(a):return np.array([dx(a,i) for i in range(2)])
    def curl(a):return np.array([dx(a,1),-dx(a,0)])
    def shift(a,i,j):return np.roll(a,(i,j),axis=(-2,-1))
    def G(a):
        s=n//16
        return (.31*a+.18*(shift(a,s,0)+shift(a,-s,0))
                +.165*(shift(a,s,s)+shift(a,-s,-s)))
    def filt(a):return shift(a,n//8,0)-shift(a,0,n//8)
    def tau(a,b):return G(a*b)-G(a)*G(b)
    nu=.018
    parts=[]
    for t in np.arange(16)*2*np.pi/16:
        a=np.sin(x+.15)+.48*np.cos(2*y+.6)+.61*np.sin(x+2*y+.2)
        b=.35*np.cos(2*x-y+.22)+.23*np.sin(3*x+y)
        c=.41*np.sin(x+y-.2)+.2*np.cos(2*x)
        u=curl(a+b*np.cos(t)+c*np.sin(t))+np.asarray(boost)[:,None,None]
        ut=curl(-b*np.sin(t)+c*np.cos(t))
        conv=np.array([dot(u,grad(ui)) for ui in u])
        p=op(div(conv),(k2>0)/np.maximum(1,k2))
        f=ut+conv+grad(p)-nu*lap(u)
        assert np.max(abs(div(f)))<2.e-9
        m=G(u)
        w=dot(filt(u),filt(u))
        wt=2*dot(filt(u),filt(ut))
        diss=lambda v:nu*sum(dot(grad(vi),grad(vi)) for vi in v)
        sub=.5*(G(dot(u,u))-dot(m,m))
        stress=np.array([tau(ui,u) for ui in u])
        flux=-sum(dot(grad(m[i]),stress[i]) for i in range(2))
        # Use raw moments for the third central moment.
        third=.5*(G(u*dot(u,u))-m*G(dot(u,u))
                  -2*sum(m[i]*stress[i] for i in range(2)))
        press=tau(p,u)
        row=[w*flux,-w*G(diss(u)),sub*wt,sub*dot(m,grad(w)),
             dot(third,grad(w)),dot(press,grad(w)),w*tau(u,f).sum(0),
             nu*sub*lap(w),w*diss(m)]
        parts.append([np.mean(a) for a in row])
    sums=np.mean(parts,axis=0)
    assert min(abs(sums[[0,2,5]]))>1.e-7
    assert abs(sums.sum())<2.e-11
    print("balance",n,"mean W*Pi %.9g time %.9g pressure %.9g"%tuple(sums[[0,2,5]]))
    return sums[:2]

if __name__=="__main__":
    scalar()
    a=balance(48,[0,0])
    b=balance(64,[.7,-.5])
    assert np.max(abs(a-b))<1.e-11
    print("stationary balance, nonzero pressure/test terms and mean-shift control: PASS")
