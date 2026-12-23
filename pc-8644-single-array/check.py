"""Single-PTA forecast. No files, external datasets or network access needed."""
import os
for key in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import sys
import numpy as np
from math import sqrt, pi

def ensure(c):
    if not c:
        raise ArithmeticError("check failed")

P,B=100,30
F=np.array([0.,.25,.50,.75,.90,1.])
rates=(.3,1.,3.)
white=(100.,300.,1000.)
Y=365.25*86400
j=np.arange(1.,B+1.)
I=np.eye(P)
def sky(rng,n):
    z=rng.uniform(-1,1,n)
    a=rng.uniform(0,2*pi,n)
    r=np.sqrt(1-z*z)
    return np.column_stack((r*np.cos(a),r*np.sin(a),z))

def design(offset=.25):
    rng=np.random.default_rng(864401)
    p=sky(rng,P)
    x=(1-p@p.T)/2
    H=.5+1.5*x*np.log(np.maximum(1.e-30,x))-.25*x
    np.fill_diagonal(H,1.)
    # Optimal projected cross weight at a fixed reference white level.
    K=np.linalg.inv(H+.25*I)
    J=K@H@K
    d=np.linalg.solve(K*K,np.diag(J))
    W=J-(K*d)@K
    ensure(np.abs(np.diag(W)).max()<1.e-10)
    np.fill_diagonal(W,0.)
    W=(W+W.T)/2
    W=W/np.sum(W*H)

    t=(np.arange(780)+.5+rng.uniform(-.14,.14,780))/780
    t=t[rng.random(780)>.10]
    def wave(k):
        v=np.outer(t,2*pi*k)
        return np.stack((np.cos(v),np.sin(v)),axis=2).reshape(len(t),-1)
    fit=np.column_stack((np.ones(len(t)),t,t*t,wave(j)))
    R=np.linalg.pinv(fit)[3:]
    ensure(np.max(abs(R@fit-np.eye(2*B,2*B+3,3)))<1e-9)
    nu=(j[:,None]+np.array([-offset,offset])).ravel()
    U=R@wave(nu)
    def model(k,A,slope):
        return (A*Y*1.e9)**2/(12*pi*pi*30)*(k/30)**(-slope)
    b=model(j,2.4e-15,13/3)
    q=np.repeat(.5*model(nu,2.4e-15,13/3),2)
    U=U*np.sqrt(q)
    S=U@U.T
    Nred=np.diag(np.repeat(model(j,1.e-15,4.),2))
    L=.5*(U**2).reshape(B,2,B,4).sum(axis=(1,3))
    L=L/b[:,None]
    ensure(np.linalg.cond(L)<30)
    D=(-np.diff(np.eye(B),n=2,axis=0))[3:23]
    ensure(np.all(np.argmax(D,axis=1)==np.arange(4,24)))
    C=D@(np.diag(j**(2/3))@np.linalg.inv(L))/b[None,:]
    mean=C@(.5*np.diag(S).reshape(B,2).sum(axis=1))
    ensure(np.max(abs(mean-D@(j**(2/3))))<1.e-10)
    return p,H,W,t,R,U,S,Nred,L,C,mean

def pipeline(data,sigma,red=1.):
    p,H,W,t,R,U,S,Nred,L,C,mean=data
    N=sigma**2*(R@R.T)+red**2*Nred
    # Covariance of cross products in each pair of real quadratures.
    WH=W@H
    v=2*(np.trace(WH@WH)*S*S+2*np.trace(WH@W)*S*N+np.trace(W@W)*N*N)
    cov=C@(.25*v.reshape(B,2,B,2).sum(axis=(1,3)))@C.T
    inv=np.linalg.inv(np.linalg.cholesky(cov))
    def score(y):
        raw=.5*((y@W)*y).sum(axis=-1).reshape(-1,B,2).sum(axis=-1)
        z=raw@C.T-mean
        return np.column_stack((((z@inv.T)**2).sum(axis=1),z[:,10]/sqrt(cov[10,10])))
    return np.linalg.cholesky(N),score,inv

def marks(rng,p,n):
    om=sky(rng,n)
    axis=np.cross(om,[0.,0.,1.])
    axis/=np.linalg.norm(axis,axis=1)[:,None]
    perp=np.cross(om,axis)
    x=axis@p.T
    y=perp@p.T
    den=2*np.maximum(1.e-16,1+om@p.T)
    plus=(x*x-y*y)/den
    cross=2*x*y/den
    pol=rng.uniform(0,2*pi,(n,1))
    c,s=np.cos(pol),np.sin(pol)
    incl=rng.uniform(-1.,1.,(n,1))
    resp=(.5*(1+incl*incl))*(c*plus+s*cross)+1j*incl*(c*cross-s*plus)
    phase=rng.uniform(0,2*pi,(n,1))
    lag=rng.uniform(0,2*pi,(n,len(p)))
    radius=(.2**3+(1-.2**3)*rng.random((n,1)))**(1/3)
    rms=sqrt(3*(1-.2)/(1-.2**3))
    z=sqrt(15/2)*resp*np.exp(1j*phase)*(1-np.exp(1j*lag))/(radius*rms)
    return z

def discrete(rng,p,U,m,rate):
    lam=np.repeat(.5*np.minimum(40,rate*(10/j)**(11/3)),2)
    count=rng.poisson(lam,size=(m,2*B))
    out=np.zeros((m*2*B,P),complex)
    idx=np.repeat(np.arange(m*2*B),count.ravel())
    for k in range(0,len(idx),3072):
        ii=idx[k:k+3072]
        z=marks(rng,p,len(ii))
        start=np.r_[0,np.nonzero(np.diff(ii))[0]+1]
        out[ii[start]]+=np.add.reduceat(z,start,axis=0)
    z=out.reshape(m,2*B,P)/np.sqrt(lam)[None,:,None]
    return U@np.stack((z.real,z.imag),axis=2).reshape(m,4*B,P)

def check(data):
    p,H,W,t,R,U,S,Nred,L,C,mean=data
    ensure(abs(np.sum(W*H)-1)<1.e-12 and np.max(abs(np.diag(W)))==0)
    # Check the HD normalization and zero quadrature bias independently.
    rng=np.random.default_rng(864402)
    z=marks(rng,p[:6],60000)
    err=max(np.max(abs(x.T@x/len(z)-H[:6,:6])) for x in (z.real,z.imag))
    ensure(err<.055 and np.max(abs(z.real.T@z.imag/len(z)))<.04)
    test=design(0.)
    ensure(np.max(abs(test[8]-np.eye(B)))<1.e-12)
    # Independent Gaussian contraction for one null contrast.
    NL,score,inv=pipeline(data,100.)
    T=np.diag(.5*np.repeat(C[10],2))
    N=NL@NL.T
    direct=sum(2*np.trace(T@x@T@y)*np.trace(W@A@W@D)
               for x,A in ((S,H),(N,I)) for y,D in ((S,H),(N,I)))
    cov=np.linalg.inv(inv.T@inv)
    ensure(abs(direct/cov[10,10]-1)<1.e-9)
    print("epochs %d condition %.4f angular control error %.4f"%(len(t),np.linalg.cond(L),err))
    print("timing, covariance, angular and on-grid controls passed",flush=True)

def guard(cal,ns):
    p,H,W,t,R,U,S,Nred,L,C,mean=data=design()
    _,score,inv=pipeline(data,100.)
    LG=np.linalg.cholesky(S)
    LH=np.linalg.cholesky(H)
    LW=np.linalg.cholesky(1.e4*R@R.T)
    LR=np.linalg.cholesky(Nred)
    def components(rng,m):
        def normal():
            return rng.standard_normal((m,2*B,P))
        return LG@normal()@LH.T, LW@normal(), LR@normal()
    rng=np.random.default_rng(2864403)
    bound=[]
    for i in range(0,cal,32):
        m=min(32,cal-i)
        g,w,r=components(rng,m)
        corners=[a*g+w+b*r for a in (.8,1.2) for b in (1.,2.)]
        hi=np.zeros(m)
        for j0,y in enumerate(corners):
            wy=y@W
            for x in corners[:j0+1]:
                raw=.5*(wy*x).sum(axis=-1).reshape(m,B,2).sum(axis=2)
                u=(raw@C.T-mean)@inv.T
                hi=np.maximum(hi,(u*u).sum(axis=1))
        if i==0:
            for a,b in ((1.,1.5),(.8,2.),(1.2,2.),(.91,1.93)):
                ensure(np.max(score(a*g+w+b*r)[:,0]-hi)<1e-7)
        bound.extend(hi)
    cut=np.sort(bound)[19*(cal+1)//20-1]
    print("guard threshold %.4f"%cut,flush=True)
    rng=np.random.default_rng(2864404)
    hits=np.zeros((3,len(F)),dtype=int)
    for i in range(0,ns,32):
        m=min(32,ns-i)
        g,w,r=components(rng,m)
        h=discrete(rng,p,U,m,1.)
        for k,(a,b) in enumerate(((1.,1.),(1.2,2.),(.8,1.))):
            for j0,f in enumerate(F):
                y=a*(sqrt(f)*g+sqrt(1-f)*h)+w+b*r
                hits[k,j0]+=np.count_nonzero(score(y)[:,0]>cut)
    print("guard primary / high-high / low-standard hits",hits.tolist(),flush=True)


def run(cal,ns):
    data=design()
    check(data)
    p,H,W,t,R,U,S,Nred,L,C,mean=data
    LH=np.linalg.cholesky(H)
    LS=np.linalg.cholesky(S)
    pipelines=[pipeline(data,s) for s in white]
    def normal(rng,m):
        return rng.standard_normal((m,2*B,P))
    def null(rng,m):
        signal=LS@normal(rng,m)@LH.T
        noise=normal(rng,m)
        return np.stack([score(signal+NL@noise) for NL,score,_ in pipelines])
    base=864400 if cal==599 else 1864400
    rng=np.random.default_rng(base+3)
    z=np.concatenate([null(rng,min(32,cal-i)) for i in range(0,cal,32)],axis=1)
    rank=19*(cal+1)//20
    cutoff=np.sort(z,axis=1)[:,rank-1,:]
    print("calibration %d order %d validation %d"%(cal,rank,ns))
    print("cutoffs combined / one bin",np.round(cutoff,4).tolist(),flush=True)
    print("rate10 sigma smooth   combined_hits single_hits mean_combined")
    for ir,rate in enumerate(rates):
        rng=np.random.default_rng(base+10+ir)
        cases=range(3) if rate==1 else range(1)
        scores=np.empty((len(cases),len(F),ns,2))
        for i in range(0,ns,32):
            m=min(ns-i,32)
            g=LS@normal(rng,m)@LH.T
            b=discrete(rng,p,U,m,rate)
            n=normal(rng,m)
            for r in cases:
                NL,score,_=pipelines[r]
                eps=NL@n
                for l,f in enumerate(F):
                    scores[r,l,i:i+m]=score(eps+sqrt(f)*g+sqrt(1-f)*b)
        for r in cases:
            for l,f in enumerate(F):
                a=scores[r,l]
                h=(a>cutoff[r]).sum(axis=0)
                print("%4.1f %4d  %.2f       %4d          %4d        %.4f"%(
                    rate,white[r],f,h[0],h[1],a[:,0].mean()),flush=True)
            if ns>=4000:
                ensure(abs(scores[r,-1,:,0].mean()-20)<1.2)
    # After the pilot, add null misspecification diagnostics. Use fresh skies.
    rng=np.random.default_rng(base+20)
    model=pipelines[0]
    NL,score,_=model
    red2=pipeline(data,white[0],red=2.)[0]
    hits=np.zeros((3,2),dtype=int)
    for i in range(0,ns,32):
        m=min(ns-i,32)
        g=LS@normal(rng,m)@LH.T
        n=normal(rng,m)
        for k,out in enumerate((g+red2@n,1.2*g+NL@n,.8*g+NL@n)):
            hits[k]+=(score(out)>cutoff[0]).sum(axis=0)
    print("null stress doubled red amplitude, signal x1.2 or x0.8",hits.tolist())
    if cal==7999:
        guard(cal,ns)
    print("finite checks passed")

if __name__=='__main__':
    if sys.argv[1:]==['--pilot']:
        run(599,256)
    elif sys.argv[1:]==['--controls']:
        check(design())
        print("finite checks passed")
    else:
        run(7999,4096)
