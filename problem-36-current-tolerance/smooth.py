"""Fourier shape optimization. Python 3.12, NumPy, SciPy.
Set HH_TARGET to the authorized target.json and FILAMENTS to the compiled library.
"""
import ctypes as ct, json,sys,os,time
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial import cKDTree
from functools import lru_cache
P=np.pi
G=np.array([[1.,1,1],[-1,-1,1],[1,-1,-1],[-1,1,-1]])
lam=ct.CDLL(os.environ['FILAMENTS']).normal
lam.restype=None
lam.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*8
m,n,rc,zs=np.array(json.load(open(os.environ['HH_TARGET']))['modes']).T
cover=P/256*np.linalg.norm([abs(rc).sum(),abs(2*n*rc).sum(),abs(2*n*zs).sum()])+P/128*np.linalg.norm([abs(m*rc).sum(),abs(m*zs).sum()])
norm=lambda a:np.linalg.norm(a,axis=-1)
def dot(a,b):return np.sum(a*b,axis=-1)
def four(k,t,d):
    j=np.arange(k)
    w=(j+1)//2
    L=t[...,None]*w+(j%2==0)*(P/2)+P/2*d
    return np.sin(L)*w**d
@lru_cache(None)
def mat(k,count,d):
    return four(k,2*P*np.arange(count)/count,d)
@lru_cache(None)
def surface(u,v,phase=0.):
    f=((np.arange(u)+.5)*P/2/u).repeat(v)
    t=np.tile((np.arange(v)+phase)*2*P/v,u)
    x,y=np.cos(f),np.sin(f)
    a=t[:,None]*m-2*f[:,None]*n
    c,b=np.cos(a),np.sin(a)
    R,Z=c@rc,b@zs
    Rf,Zf=b@(2*n*rc),-c@(2*n*zs)
    Rt,Zt=-b@(m*rc),c@(m*zs)
    D=np.array([x*R,y*R,Z]).T.copy()
    normal=np.cross(np.array([x*Rf-y*R,y*Rf+x*R,Zf]).T,np.array([x*Rt,y*Rt,Zt]).T)
    w=norm(normal)
    return D,np.ascontiguousarray(normal/np.sqrt(w*w.sum())[:,None])
@lru_cache(None)
def tree():
    X=surface(64,128,.5)[0]
    return cKDTree((X[None,:,:]*G[:,None,:]).reshape(-1,3))
def separate(z):
    return z[:-3].reshape(4,-1,3),np.r_[1.,z[-3:]]
def field(z,u,v,nc,diff=True):
    C,I=separate(z)
    k=C.shape[1]
    X,N=surface(u,v)
    Y=mat(k,nc,0)@C
    T=mat(k,nc,1)@C
    F=np.empty(u*v)
    J,K=(np.zeros((u*v,4,nc,3)),np.empty((u*v,4))) if diff else (None,None)
    lam(len(X),nc,*[d.ctypes.data if d is not None else None for d in (X,N,Y,T,I,F,J,K)])
    if not diff:return F
    A=(J.reshape(-1,nc,3).transpose(0,2,1)@mat(k,nc,0)).transpose(0,2,1)
    return F,np.c_[A.reshape(u*v,-1),K[:,1:]]
def pack(C,I):return np.r_[C.ravel(),I[1:]]
def circle(rad=.69,R=1.,tilt=0.):
    f=(np.arange(4)+.5)*P/8
    a=np.c_[np.cos(f),np.sin(f),np.zeros(4)]
    z=np.array([0.,0,1.])
    return pack(np.stack([a*R,np.tile(rad*z,(4,1)),a*rad],axis=1),np.ones(4))
def resize(z,r):
    C,I=separate(z)
    v=np.zeros((4,2*r+1,3))
    v[:,:min(C.shape[1],2*r+1)]=C[:,:2*r+1]
    return pack(v,I)
def save(z,path):
    c,i=separate(resize(z,16))
    with open(path,'w') as out: json.dump(dict(schema=1,currents=i.tolist(),coils=c.transpose(0,2,1).tolist()),out)
def load(path):
    a=json.load(open(path))
    return pack(np.array(a['coils']).transpose(0,2,1).copy(),np.array(a['currents']))
def extrema(a):
    return np.where((a<=np.roll(a,1,axis=-1))&(a<np.roll(a,-1,axis=-1)))
LIMITS=[24.093,5.320,5.219,.095070]
def geom(z,N=96,tight=.0):
    C,I=separate(z)
    k=C.shape[1]
    M,V,A=[mat(k,N,i) for i in range(3)]
    Y,T,R=[p@C for p in (M,V,A)]
    L=norm(T)
    E=T/L[:,:,None]
    U=R-dot(R,E)[:,:,None]*E
    curvature=norm(U)/L**2
    mean=dot(curvature**2,L)/L.sum(1)
    unit=U/np.maximum(1.e-15,norm(U))[:,:,None]
    dR=unit/(L[:,:,None]**2)
    dT=-(2*curvature[:,:,None]*E+dot(R,E)[:,:,None]*dR)/L[:,:,None]
    coeff=np.zeros((4,k,3))
    con=[]
    def add(r,rate):
        con.append((r,rate))
    def single(i,row):
        H=coeff.copy()
        H[i]=row
        return np.r_[H.ravel(),0.,0.,0.]
    V0=np.einsum('nk,inl->ikl',V,E)/N
    add((LIMITS[0]-.043*tight-L.sum()*2*P/N)/10,np.r_[-2*P/10*V0.ravel(),0.,0.,0.])
    for i in range(4):
        w=2*curvature[i]*L[i]
        g1=M.T@Y[i]*0+V.T@(w[:,None]*dT[i]+(curvature[i]**2-mean[i])[:,None]*E[i])
        g2=A.T@(dR[i]*w[:,None])
        add((LIMITS[1]-.056*tight-mean[i])/20,single(i,-(g1+g2)/L[i].sum()/20))
        if i>0:
            row=np.zeros_like(z)
            row[-4+i]=.4
            add(.4*(I[i]-.5005),row)
            add(.4*(1.4995-I[i]),-row)
    ii,jj=extrema(-curvature)
    ix=curvature[ii,jj]>3.25
    ii,jj=ii[ix],jj[ix]
    t=jj*(2*P/N)
    peak=curvature.max()
    if len(t):
        def cur(a):
            tv,rv=(np.einsum("nk,nkj->nj",four(k,a,d),C[ii]) for d in (1,2))
            v=norm(tv)
            tg=tv/v[:,None]
            u=rv-dot(rv,tg)[:,None]*tg
            yy=norm(u)
            m=yy/v**2
            B=u/(yy*v**2)[:,None]
            A=-(2*m[:,None]*tg+dot(rv,tg)[:,None]*B)/v[:,None]
            return m,A,B
        for dl in (P/N,.25*P/N,.002*P/N):
            lo,mid,hi=cur(t-dl)[0],cur(t)[0],cur(t+dl)[0]
            t+=np.clip((hi-lo)*dl/2/np.maximum(2*mid-hi-lo,1.e-13),-P/N,P/N)
        curv,dc1,dc2=cur(t)
        peak=curv.max()
        for i,y,a,b,c in zip(ii,t,dc1,dc2,curv):
            add((LIMITS[2]-.08*tight-c)/16,single(i,-(np.outer(four(k,y,1),a)+np.outer(four(k,y,2),b))/16))
    # Minimize the squared separation on the *smooth* curves near each coarse minimum.
    cmin=10.
    candidates=[]
    YY=dot(Y,Y)
    for i in range(4):
        for j in range(i,4):
            for g in range(int(i==j),4):
                Z=Y[j]*G[g]
                if norm(C[i,0]-C[j,0]*G[g])>norm(Y[i]-C[i,0]).max()+norm(Z-C[j,0]*G[g]).max()+.3:continue
                d2=YY[i,:,None]+YY[j,None,:]-2*(Y[i]@Z.T)
                if d2.min()>.16**2:continue
                ix,jx=np.where((d2<.16**2)&(d2<=np.roll(d2,1,0))&(d2<np.roll(d2,-1,0))&
                              (d2<=np.roll(d2,1,1))&(d2<np.roll(d2,-1,1)))
                kept=[]
                for l,o in sorted(zip(ix,jx),key=lambda uv:d2[uv])[:14]:
                    if any(min((a-l)%N,(l-a)%N)<N/26 and min((b-o)%N,(o-b)%N)<N/26 for a,b in kept):continue
                    kept.append((l,o))
                    candidates.append([i,j,g,l,o])
    if candidates:
        ii,jj,gg,ll,oo=np.array(candidates).T
        t,b=ll*2*P/N,oo*2*P/N
        Y1=C[ii]
        Y2=C[jj]*G[gg,None,:]
        for _ in range(5):
            def ev(W,L,d):
                return np.einsum('ij,ijk->ik',four(k,L,d),W)
            u=ev(Y1,t,0)-ev(Y2,b,0)
            d1,d2=ev(Y1,t,1),ev(Y2,b,1)
            D1=dot(d1,d1)+dot(u,ev(Y1,t,2))
            D2=dot(d2,d2)-dot(u,ev(Y2,b,2))
            E12=dot(d1,d2)
            b1,b2=-dot(u,d1),dot(u,d2)
            det=D1*D2-E12**2
            dt=np.where(det>1e-12,(D2*b1+E12*b2)/det,b1/D1)
            db=np.where(det>1e-12,(D1*b2+E12*b1)/det,b2/D2)
            t=t+np.clip(dt,-.078,.078)
            b=b+np.clip(db,-.078,.078)
        u=ev(Y1,t,0)-ev(Y2,b,0)
        dd=norm(u)
        kept=set()
        for p in dd.argsort():
            i,j,g=ii[p],jj[p],gg[p]
            key=(i,j,g,round(t[p]% (2*P),4),round(b[p]% (2*P),4))
            if key in kept:continue
            kept.add(key)
            w=u[p]/dd[p]
            D=single(i,np.outer(four(k,t[p],0),w))-single(j,np.outer(four(k,b[p],0),G[g]*w))
            add(dd[p]-LIMITS[3]-.003*tight,D)
            cmin=min(cmin,dd[p])
    # Closest boundary points and the official cover allowance.
    d,ix=tree().query(Y)
    ii,jj=extrema(d)
    for i,j in zip(ii,jj):
        if d[i,j]>.2+cover+.07: continue
        h=(Y[i,j]-tree().data[ix[i,j]])/d[i,j]
        add(d[i,j]-.2-cover-.0046-.009*tight-6/N**2,single(i,np.outer(M[j],h)))
    w=(np.arange(k)+1)//2
    d4=(w[None,:]**4*norm(C)).sum(1)
    for i in range(4):
        if d4[i]>2000.:
            add((4900-d4[i])/10000,single(i,-w[:,None]**4*C[i]/np.maximum(norm(C[i])[:,None],1.e-15)/10000))
    # residual and Jacobian of a small speed penalty
    S=mat(k,48,1)
    T1=S@C
    v1=norm(T1)
    sp=v1-v1.mean(axis=1)[:,None]
    Js=np.zeros((4,len(S),len(z)))
    tmp=S[None,:,:,None]*(T1/v1[:,:,None])[:,:,None,:]
    tmp-=tmp.mean(axis=1)[:,None]
    for i in range(4):Js[i,:,i*k*3:(i+1)*k*3]=tmp[i].reshape(len(S),-1)
    report=np.array([L.sum()*2*P/N,peak,mean.max(),cmin,d.min()-cover,d4.max(),L.min(),L.max()])
    return np.array([a for a,b in con]),np.stack([b for a,b in con]),sp.ravel()/14,Js.reshape(-1,len(z))/14,report
if __name__=='__main__':
    z=resize(circle(),5)
    F,J=field(z,12,20,112)
    r=np.random.default_rng(2)
    v=r.normal(size=len(z))
    delta=1.e-6
    g=(field(z+delta*v,12,20,112,False)-field(z-delta*v,12,20,112,False))/(2*delta)
    print('analytic check',norm(g-J@v)/norm(g),'circular J',F@F,'surface cover',cover)
    print(geom(z)[4])

