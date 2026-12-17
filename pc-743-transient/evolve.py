"""Independent short-time sPTT computation for PC-743. NumPy only.
Run in this directory. Scale all extensive observables by horizontal area.
"""
from state import np,P,pi,profile,polys,alpha,kap,beta,Wi,eps,R
import sys
def simulate(M,N,B,nstep,duration=.16,a=.02,d=25.):
    # Full complex Fourier grid, with padded collocation for products.
    K=3*M+2
    ell=P.basis(N-1)
    y=np.r_[-1.,ell.deriv().roots(),1.]
    w=2/(N*(N-1)*ell(y)**2)
    gap=y[:,None]-y[None,:]
    D=(ell(y)[:,None]/ell(y)[None,:])/(gap+np.eye(N))
    D-=np.diag(D.sum(axis=1))
    DY=lambda u:np.einsum('ij,abj...->abi...',D,u)
    def deriv(u):
        return np.stack((ix*u,DY(u),iz*u),axis=-1)
    def ft(u):
        return np.fft.fftn(u,axes=(0,1),norm='forward')[ix0,iz0]
    def grid(u):
        x=np.zeros((K,K)+u.shape[2:],complex)
        x[ix0,iz0]=u
        return np.fft.ifftn(x,axes=(0,1),norm='forward').real
    ind=np.arange(-M,M+1)
    ix0,iz0=ind[:,None]%K,ind[None,:]%K
    k=6*pi/10;m=2*pi/10
    l=k*ind[:,None];r=m*ind[None,:]
    ix=1j*l[:,:,None,None];iz=1j*r[:,:,None,None]
    wave=l*l+r*r
    nz=(ind!=0)[None,:,None]
    V=polys([P.basis(j).integ(2,lbnd=-1) for j in range(2,B+2)],y,w)
    L=polys([P.basis(j).integ(1,lbnd=-1) for j in range(1,B+1)],y,w)
    def basis(px,pz):
        s=px*px+pz*pz
        A=np.zeros((N,3,2*B),complex)
        if s==0:
            A[:,0,:B]=L;A[:,2,B:]=L
        else:
            A[:,0,:B]=1j*px/s*(D@V);A[:,1,:B]=V;A[:,2,:B]=1j*pz/s*(D@V)
            A[:,0,B:]=pz*L/np.sqrt(s);A[:,2,B:]=-px*L/np.sqrt(s)
        assert np.max(abs(A[[0,-1]]))<1.e-9
        A[[0,-1]]=0.
        T=A.reshape(3*N,-1)
        S=np.sqrt(w.repeat(3))[:,None]
        u=np.linalg.qr(S*T,mode='reduced')[0]/S
        g=np.einsum('ij,jab->iab',D,u.reshape(N,3,2*B)).reshape(3*N,-1)*S
        ev,U=np.linalg.eigh(g.conj().T@g)
        return u@U,ev+s
    tbl=[basis(X,Z) for X in l[:,0] for Z in r[0]]
    shape=(2*M+1,2*M+1)
    A=np.stack([e[0] for e in tbl]).reshape(*shape,3*N,2*B)
    eig=np.stack([e[1] for e in tbl]).reshape(*shape,2*B)
    Ap=np.broadcast_to(A[:,M:M+1],A.shape)
    def project(u,Q=A):
        return ((u.reshape(*shape,1,3*N)*w.repeat(3))@Q.conj())[...,0,:]
    def lift(b,Q=A):
        return (Q@b[...,None]).reshape(*shape,N,3)
    def div(C):
        return ix*C[...,0]+DY(C[...,1])+iz*C[...,2]
    # Initial data, including pressure-cancelling diagonal corrections.
    f,df,fpp=profile(y,6);g=profile(y,3)[0];chi,chip,chipp=profile(y,4)
    A0=beta*a*((k*k+m*m)*f-fpp)/alpha
    Amax=beta*abs(a)*(k*k+m*m+28)/alpha; e=R*a*a/(4*alpha)
    t=2*pi*np.arange(K)/K
    x,z=t[:,None,None],t[None,:,None]
    cx,sx=np.cos(x),np.sin(x);cz,sz=np.cos(z),np.sin(z)
    phi=d*f*cx*cz
    v0=np.zeros((K,K,N,3))
    v0[...,0]=(1-y*y)/beta+a*f*sx*cz
    v0[...,2]=-a*k/m*f*cx*sz
    C0=np.zeros((K,K,N,3,3))
    C0[...,0,0]=1+(d+Amax/m+e+1)*g+phi-e*f*f*np.cos(2*x)
    C0[...,1,1]=1+(d+1)*g+phi
    C0[...,2,2]=1+(d+(1/m+2*k/m**2)*Amax+e*k*k/m**2+1)*g+phi+2*k*A0/m**2*cx*cz-e*k*k/m**2*f*f*np.cos(2*z)
    C0[...,0,2]=C0[...,2,0]=A0/m*sx*sz
    b=project(ft(v0));C=ft(C0)
    assert np.max(abs(grid(lift(b))-v0))<1e-10
    assert np.max(abs(grid(C)-C0))<1e-9
    drive=np.zeros_like(lift(b));drive[M,M,:,0]=2
    rate=beta*eig/R
    def mean(f):return f.mean(axis=1,keepdims=True)
    def avg(f):return f.mean(axis=(0,1))@w
    def inner(a,b):return np.sum((a.conj()*b).sum(axis=(0,1))*w).real
    def modal(a):
        if a.ndim==4:a=np.sum(abs(a)**2,axis=-1)
        else:a=abs(a)**2
        return np.sqrt(a.sum(axis=0)@w)
    def rhs(b,C,measure=False):
        v=lift(b);u=grid(v);G=grid(deriv(v));T=grid(C)
        conv=ft((G@u[...,None])[...,0])
        rhsV=project((drive+alpha*div(C))/R-conv)
        GT=G@T
        rel=(1+eps*(np.trace(T,axis1=-2,axis2=-1)-3))/Wi
        advX=grid(ix[...,None]*C)*u[...,0,None,None]
        advY=grid(DY(C))*u[...,1,None,None]
        advZ=grid(iz[...,None]*C)*u[...,2,None,None]
        lap=DY(DY(C))-wave[:,:,None,None,None]*C
        lap[:,:,[0,-1]]=0
        rhsC=ft(GT+GT.swapaxes(-1,-2)-rel[...,None,None]*(T-np.eye(3))-advX-advY-advZ)+kap*lap
        if not measure:return rhsV,rhsC
        assert np.max(abs(div(v[...,None,:])))<1e-8
        low=np.min(np.linalg.eigvalsh(T))
        assert low>0
        q=u-mean(u)
        c=T[...,0,0]; ref=np.exp(mean(np.log(c)))
        lnc=np.log(c/ref)
        j=(c-ref-ref*lnc)/2
        gc=grid(deriv(C[...,0,0,None]))[...,0,:]/c[...,None]
        gr=mean(gc);gr[...,2]=0
        ext=G[...,0,0];meanx=mean(ext)
        storage=avg(j*chi)
        W=avg(chi*(c-ref)*(ext-meanx))
        Bmean=avg(2*j*chi*meanx)
        Bshear=avg(chi*(1-ref/c)*np.sum(T[...,0,1:]*G[...,0,1:],axis=-1))
        Bmove=avg(j*(u[...,1]*chip+kap*chipp)-.5*chi*lnc*ref*np.sum(q*gr,axis=-1))
        Dk=avg(.5*kap*chi*ref*np.sum((gc-gr)**2,axis=-1))
        Dl=avg(.5*chi*rel*(c-ref)*(1-1/c))
        F=C*nz[...,None,None]
        H=np.zeros_like(C);H[...,0,0]=F[...,0,0]*chi
        acc=(lift(rhsV-rate*b)+conv)*nz[...,None]
        HT=lift(project(-div(H))/eig)
        E=deriv(HT)
        power=lambda X,Y:-alpha/beta*inner(X,Y)
        own=power(H[...,0,0],E[...,0,0])
        plane=sum(power(F[...,i,j]-H[...,i,j],E[...,i,j]) for i in range(2) for j in range(2))
        cross=sum(power(F[...,i,j],E[...,i,j]) for i,j in [(0,2),(1,2),(2,0),(2,1)])
        zz=power(F[...,2,2],E[...,2,2])
        inertia=-R/beta*sum(inner(HT[...,i],acc[...,i]) for i in range(3))
        def planar(F):
            force=-ix*F[...,0]-DY(F[...,1])
            force[...,2]=0
            u=lift(project(force,Ap)/eig[:,M:M+1],Ap)
            dp=force[...,0]+DY(DY(u[...,0]))-l[:,:,None]**2*u[...,0]
            p=dp/(1j*np.where(l==0,1,l))[:,:,None]
            p[M]=-F[M,...,1,1]
            p[M]-=(p[M]@w[:,None])/2
            eta=(abs(r[0])*modal(p)+r[0]**2*modal(u))/np.sqrt(pi**2/4+r[0]**2)
            return u,eta
        hA,eA=planar(H);hB,eB=planar(F)
        W2=power(H[...,0,0],ix[...,0]*hB[...,0])
        lh=np.sqrt(pi*pi/4+r[0]**2)
        h=modal(hA)+eA/lh
        ab=np.abs(np.sum(hA.conj()*hB,axis=(0,3))@w)
        I=alpha/beta*np.sum(r[0]**2*ab+eA*eB)
        mc=alpha/beta*np.sum(modal(F[...,:2,2])*(abs(r[0])*h+eA))
        zc=alpha/beta*np.sum(modal(F[...,2,2])*abs(r[0])*eA/lh)
        ac=R/beta*np.sum(modal(acc)*h)
        assert abs(W-(own+plane+cross+zz+inertia))<2e-7
        assert abs(W-W2)<=I+mc+zc+ac
        return dict(J=storage,W=W,mean=Bmean,shear=Bshear,move=Bmove,diff=Dk,relax=Dl,
            self=own,plane=plane,mixed=cross,zz=zz,inertial=inertia,W2=W2,I=I,M=mc,Z=zc,A=ac,low=low)
    dt=duration/nstep
    history=[]
    intervals=nstep//4
    assert nstep%8==0
    for step in range(nstep+1):
        if step%(nstep//intervals)==0:history.append(rhs(b,C,True))
        if step==nstep:break
        vb,vc=rhs(b,C)
        nb,nc=rhs((b+dt/2*vb)/(1+dt/2*rate),C+dt/2*vc)
        b=((1-dt/2*rate)*b+dt*nb)/(1+dt/2*rate)
        C=C+dt*nc
    q=np.ones(intervals+1)
    q[1:-1:2]=4;q[2:-1:2]=2
    q/=3*intervals
    result={key:q@[h[key] for h in history] for key in history[0]}
    result['low']=min(h['low'] for h in history)
    result['J0']=history[0]['J'];result['J1']=history[-1]['J']
    result['storage']=(result['J1']-result['J0'])/duration
    result['defect4']=result['storage']+result['diff']+result['relax']-result['mean']-result['shear']-result['move']-result['W']
    result['defect5']=result['W']-sum(result[k] for k in ['self','plane','mixed','zz','inertial'])
    return result
if __name__=='__main__':
    for params in [(3,24,14,128),(4,32,20,256),(5,40,26,512)][:int(sys.argv[1]) if len(sys.argv)>1 else 3]:
        print('M,N,B,steps',*params,flush=True)
        for k,v in simulate(*params).items():print(k,format(v,'.11g'),flush=True)
