from explore import *
import decimal
from decimal import Decimal as DD
from fractions import Fraction as Fr
decimal.getcontext().prec=64
lib=ct.CDLL(os.environ['HH_PRECISE'])
lib.trace.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_int,ct.c_int]
lib.trace.restype=None
def add(a,b):
    h=a[...,0]+b
    t=h-a[...,0]
    lo=(a[...,0]-(h-t))+(b-t)+a[...,1]
    u=h+lo
    return np.stack([u,lo-(u-h)],axis=-1)
def flow(X,num,dir=1,rot=0):
    a=np.zeros((num+1,2,2))
    a[0]=X
    a[0,1]*=dir
    lib.trace(E.numerator,E.denominator,a.ctypes.data,num,rot)
    a[:,1]*=dir
    return a
def solve_saddle(c):
    a=np.stack((c,np.zeros(2)),axis=-1)
    M=J(float(E),c)[1]
    for _ in range(3):
        p=flow(a,1)[1]
        a=add(a,np.linalg.solve(np.eye(2)-M,(p-a).sum(-1)))
    return a
def center(j,K):
    e=float(E)
    y=mid(e,j)
    a=np.array([[y,0],[0.,0.]])
    F=sadd[1][0].copy()
    F[1]*=-j
    V=sadd[1][1]
    w=np.linalg.inv(V)[0] if j==-1 else np.linalg.inv(V)[1]*R
    for n in [24,K+3,K+3,K+3]:
        path=flow(a,n)
        dev=(path[-1]-F).sum(-1)
        H=J(e,path[:-1,:,0])[1]
        T=w
        for B in H[::-1]:T=T@B
        corr=-w@dev/T[0]
        a=add(a,np.array([corr,0.]))
    return flow(a,1,1,1)[1]
def pathframe(d,l,r):
    # Missing positions -l and r will be covered by the two saddle boxes.
    T=center(1-2*d,max(l,r))
    path=np.concatenate([flow(T,l,-1)[:0:-1],flow(T,r)])
    c,V=sadd[d]
    c1,V1=sadd[1-d]
    M=J(float(E),path[:-1,:,0])[1]
    x=np.linalg.solve(V,(path[0]-c).sum(-1))
    y=np.linalg.solve(V1,(path[-1]-c1).sum(-1))
    U=[V[:,0]*x[0]];S=[-V1[:,1]*y[1]]
    for m in M:U.append(m@U[-1])
    for m in M[::-1]:S.append(np.linalg.solve(m,S[-1]))
    W=np.stack((U,S[::-1]),axis=2)
    b=np.linalg.det(W)
    print('branch',d,'saddle coordinates',x,y,'area',b[l],'variation',np.ptp(b)/abs(b[l]))
    return path,W,M,x[0],y[1]
def D2(x):
    # Central differences of complex-step derivatives in the search.
    ans=[]
    for c in np.eye(2):
        t=c*2.e-5
        ans.append((J(float(E),x+t)[1]-J(float(E),x-t)[1])/8.e-5)
    return np.stack(ans,axis=3)
def box(name,c,U,V):
    def strv(y):
        return format(DD(float(y[0]))+DD(float(y[1])) if np.ndim(y) else DD(float(y)),'.48f')
    return dict(name=name,center=list(map(strv,c)),u=list(map(strv,U)),s=list(map(strv,V)),segments=1)
def chain(d,data,A,B,base,noise,pad):
    path,W,M,x,y=data
    out=[]
    V0=sadd[d][1];V1=sadd[1-d][1]
    R1=np.linalg.inv(W[1])@V0
    R2=np.linalg.inv(V1)@W[-1]
    start=abs(R1[1,1])*B/np.exp(lam)
    end=A/abs(R2[0,0])
    W=W[1:-1]
    Z=path[1:-1]
    inv=np.linalg.inv(W[1:])
    C=D2(Z[:-1,:,0])
    K=np.abs(np.einsum('nij,njkl,nka,nlb->niab',inv,C,W[:-1],W[:-1]))
    print('start-end',start,end,'nonlinear sum',K.sum(axis=(0,2,3)))
    # Each half width pays for transport into the next local coordinate system.
    gap=noise*np.linalg.norm(inv,axis=2)
    if len(path)==201:
        shift=(flow(path[100],1)[1]-path[101]).sum(-1)
        gap[99]+=1.25*np.abs(inv[99]@shift)
    U0=np.zeros((len(W),2))
    U0[:,0]=end*base
    U0[:,1]=start*base
    rho=U0.copy()
    for i in range(80):
        err=np.einsum('niab,na,nb->ni',K,rho[:-1],rho[:-1])*pad+gap
        seq=U0.copy()
        seq[1:,1]+=err[:,1].cumsum()
        seq[:-1,0]+=err[::-1,0].cumsum()[::-1]
        if np.max(seq)>1e-3: raise ValueError(('divergence',i,np.argmax(seq)//2,np.max(seq)))
        if np.max(np.abs(seq-rho)/rho)<1.e-9:break
        rho=seq
    print('widths',rho[0],rho[-1], 'iterations',i,'least physical',np.min(rho/np.linalg.norm(np.linalg.inv(W),axis=2)))
    for k,(c,w,v) in enumerate(zip(Z,W,rho)):
        out.append(box(('A' if d==0 else 'B')+str(k),c,w[:,0]*v[0],w[:,1]*v[1]))
    return out
def parameters(energy):
    global E,sadd,lam
    E=Fr(energy)
    S,lam=saddles(float(E))
    sadd=[(solve_saddle(c),v) for c,v in S]
def make(energy,sizes,margin,base,noise,pad):
    parameters(energy)
    chains=[pathframe(i,*sizes[2*i:2*i+2]) for i in range(2)]
    A=np.abs([q[3] for q in chains])*margin
    B=np.abs([q[4] for q in chains][::-1])*margin
    hsets=[box(str(i),c,V[:,0]*A[i],V[:,1]*B[i]) for i,(c,V) in enumerate(sadd)]
    edges=[['0','0'],['1','1']]
    for i,ch in enumerate(chains):
        a=chain(i,ch,A[1-i],B[i],base,noise,pad)
        hsets+=a
        names=[str(i)]+[z['name'] for z in a]+[str(1-i)]
        edges+=list(map(list,zip(names,names[1:])))
    return dict(E=str(E),integrator=dict(bits=136,order=25,tm_degree=2,step='1/6'),hsets=hsets,coverings=edges)
if __name__=='__main__':
    import json
    cert=make(sys.argv[1],list(map(int,sys.argv[3:7])),*map(float,sys.argv[7:]))
    with open(sys.argv[2],'w') as f:json.dump(cert,f,indent=1)
