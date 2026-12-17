"""PC-743. Instantaneous 3D sPTT budget per horizontal area. Python 3 + NumPy."""
import numpy as np
from numpy.polynomial.legendre import Legendre as P,leggauss
pi=np.pi
R,beta,Wi,eps,kap=.01,.8,150.,.001,.00005
alpha=(1-beta)/Wi
def polys(B,y,w,order=0):
    return np.array([s.deriv(order)(y) for s in B]).T
def stokes(y,w,h,k,m,N):
    # T_xx=h cos(kx) cos(mz), velocities sin-cos, cos-cos, cos-sin
    v=[P.basis(j).integ(2,lbnd=-1) for j in range(2,N+2)]
    l=[P.basis(j).integ(1,lbnd=-1) for j in range(1,N+1)]
    V,V1,V2,V3,V4=[polys(v,y,w,i) for i in range(5)]
    L,L1,L2=[polys(l,y,w,i) for i in range(3)]
    s=k*k+m*m
    dot=lambda B,C:B.T@(w[:,None]*C)
    d=np.linalg.solve(dot(V2,V2)+2*s*dot(V1,V1)+s*s*dot(V,V),-k*k*(V1.T@(w*h)))
    t=np.linalg.solve(dot(L1,L1)+s*dot(L,L),m*k*(L.T@(w*h)))
    u=(-k*(V1@d)+m*(L@t))/s
    z=(-m*(V1@d)-k*(L@t))/s
    p=((V3-s*V1)@d-k*k*h)/s
    return u,V@d,z,V1@d,p
def profile(y,r):
    g=1-y*y
    f=g**r
    return f,-2*r*y*g**(r-1),2*r*((2*r-1)*y*y-1)*g**(r-2)
def sample(a=.02,d=25.,nx=3,nz=1,N=24,ny=80,nn=64):
    k=2*pi*nx/10;m=2*pi*nz/10;s=k*k+m*m
    y,w=leggauss(ny)
    f,fp,fpp=profile(y,6)
    g,gp,gpp=profile(y,3)
    chi,_,chipp=profile(y,4)
    A=beta*a*(s*f-fpp)/alpha
    C=beta*abs(a)*(s+28)/alpha
    e=R*a*a/(4*alpha)
    dx=d+C/m+e+1
    dz=d+(1/m+2*k/m**2)*C+e*k*k/m**2+1
    dy=d+1
    t=2*pi*np.arange(nn)/nn
    cx,sx=np.cos(t)[None,:,None],np.sin(t)[None,:,None]
    cz,sz=np.cos(t)[None,None,:],np.sin(t)[None,None,:]
    def avg(H):
        return w@np.mean(H,axis=(1,2))
    def fields(f,fp,fpp,g,gp,gpp,A,chi,chipp):
        f2x=-e*(2*cx**2-1)
        E=1+dx*g+f2x*f*f
        F=d*f*cx
        c=E+F*cz
        cy=dx*gp+2*f2x*f*fp+d*fp*cx*cz
        cx0=4*k*e*sx*cx*f*f-k*d*f*sx*cz
        cz0=-m*F*sz
        lap=dx*gpp+f2x*(2*(fp*fp+f*fpp)-4*k*k*f*f)+d*(fpp-s*f)*cx*cz
        # geometric mean and derivative, evaluated from z averages
        b=np.exp(np.mean(np.log(c),axis=2,keepdims=True))
        assert np.max(abs(b-(E+np.sqrt(E*E-F*F))/2))<1e-9
        L=np.log(c/b)
        bx=b*np.mean(cx0/c,axis=2,keepdims=True)
        G2=sum((u/c-np.mean(u/c,axis=2,keepdims=True))**2 for u in (cx0,cy,cz0))
        j=(c-b-b*L)/2
        vx=a*f*sx*cz
        vz=-a*k/m*f*cx*sz
        qxx=a*k*f*cx*cz
        qxz=-m*a*f*sx*sz
        xz=A/m*sx*sz
        yy=1+dy*g+F*cz
        zz=1+dz*g+(d*f+2*k*A/m**2)*cx*cz-e*k*k/m**2*f*f*(2*cz**2-1)
        lam=(1+eps*(c+yy+zz-3))/Wi
        ct=-(vx+(1-y[:,None,None]**2)/beta)*cx0-vz*cz0+2*qxx*c+2*xz*qxz+kap*lap-lam*(c-1)
        J=avg(chi*j)
        Jdot=avg(chi*(1-b/c)*ct)*.5
        W=avg(chi*(c-b)*qxx)
        shear=avg(chi*(1-b/c)*xz*qxz)
        move=avg(kap*j*chipp-.5*chi*L*vx*bx)
        diff=avg(.5*kap*chi*b*G2)
        rel=avg(.5*chi*lam*(c-b)*(1-1/c))
        return J,Jdot,W,shear,move,diff,rel
    J,jd,W,Sh,Mv,Dk,Dl=fields(*(u[:,None,None] for u in [f,fp,fpp,g,gp,gpp,A,chi,chipp]))
    assert abs(jd+Dk+Dl-Sh-Mv-W)<1e-7
    h=d*f*chi
    u,v,z,vp,p=stokes(y,w,h,k,m,N)
    uh,vh,_,_,ph=stokes(y,w,h,k,0.,N)
    inner=lambda x,y: w@(x*y)/4
    norm=lambda *X:np.sqrt(sum(inner(x,x) for x in X))
    ell=np.sqrt(pi*pi/4+m*m)
    na=norm(uh,vh); ea=(m*norm(ph)+m*m*na)/ell; eb=m*norm(d*f)/ell
    Ip=alpha/beta*ea*eb
    Mp=alpha/beta*norm(A/m)*(m*(na+ea/ell)+ea)
    Zp=alpha/beta*norm(d*f+2*k*A/m**2)*m*ea/ell
    self_=-alpha/beta*inner(h,k*u)
    restxx=-alpha/beta*inner(d*f-h,k*u)
    yy=-alpha/beta*inner(d*f,vp)
    mixed=alpha/beta*inner(A/m,m*u+k*z)
    zz=-alpha/beta*inner(d*f+2*k*A/m**2,m*z)
    assert abs(W-self_-restxx-yy-mixed-zz)<1e-7
    return dict(J=J,Jdot=jd,W=W,shear=Sh,move=Mv,diff=Dk,relax=Dl,
                self=self_,rest_xx=restxx,yy=yy,mixed=mixed,zz=zz,
                I=Ip,M=Mp,Z=Zp,etaA=ea,etaB=eb,hA=na,dx=dx,dy=dy,dz=dz)
if __name__=='__main__':
    for N,ny,nn in [(22,64,48),(32,96,64),(42,120,96)]:
        print('N, ny, ntheta',N,ny,nn)
        for key,v in sample(N=N,ny=ny,nn=nn).items(): print(key,format(v,'.11g'))
