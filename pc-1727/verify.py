"""PC-1727 finite consistency checks. No external data or network access."""
from math import log, sqrt, pi
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
rng = np.random.default_rng(1727)
def close(x,y,tol=4.e-11):
    assert np.allclose(x,y,atol=tol,rtol=tol), (x,y)

def dagger(x):
    return x.conj().T

def matrix(r,c):
    return rng.normal(size=(r,c))+1j*rng.normal(size=(r,c))

def unit(d):
    return np.linalg.qr(matrix(d,d))[0]

def state(d,rank):
    a = matrix(d,rank)
    a = a @ dagger(a)
    return a/a.trace().real

def ent(p):
    p=p[p>1.e-14]
    return -p @ np.log(p)

def qubits():
    delta=log(3.)
    c=log(1.5)
    H=np.diag([0.,delta])
    H2=c*np.eye(2)
    had=np.array([[1.,1.],[1.,-1.]])/sqrt(2.)
    V=np.eye(4)[:,[0,3]] @ had
    def ports(x):
        t=(V @ x @ dagger(V)).reshape(2,2,2,2)
        return np.einsum('abcb->ac',t),np.einsum('abad->bd',t)
    def F(h,x):
        return np.trace(h @ x).real-ent(np.linalg.eigvalsh(x))
    thermal=np.diag(np.exp(-np.diag(H)))
    close(thermal.trace(),2*np.exp(-c))
    thermal/=thermal.trace()
    rho=np.diag([1.,0.])
    sigma=.5*np.eye(2)
    close(ports(thermal)[0],sigma)
    close(F(H2,sigma)-F(H,thermal),0)
    close(ports(rho)[1],ports(sigma)[1])
    close(np.trace(H2 @ ports(rho)[0]-H @ rho),c)
    close(ent(np.diag(sigma))-ent(np.diag(ports(sigma)[0])),0)
    D=dagger(V) @ np.kron(H,np.eye(2)) @ V-H
    vals,vec=np.linalg.eigh(D)
    close(vals,[-delta/sqrt(2),delta/sqrt(2)])
    upper=delta/2+delta**2/(4*(delta+2))
    assert upper < vals[-1]
    top=np.outer(vec[:,-1],vec[:,-1].conj())
    assert ent(np.diag(ports(top)[0]))>0.4
    for j in range(120):
        x=state(2,1+j%2)
        y,w=ports(x)
        close(y,w)
        assert F(H2,y)-F(H,x)<1.e-11
        assert ent(np.linalg.eigvalsh(x))<=ent(np.linalg.eigvalsh(y))+1.e-11
        assert F(H,y)-F(H,x)<=upper+1.e-11
        pinched=dagger(had) @ y @ had
        close(ports(pinched)[1],w)
        close(F(np.zeros_like(H),pinched),F(np.zeros_like(H),y))
    # Retain the reference when contracting the cross operator.
    a=np.array([1.,0.,0.,0.])
    b=np.array([1.,0.,0.,1.])/sqrt(2.)
    A=np.kron(V,np.eye(2))
    out=A @ np.outer(a,b) @ dagger(A)
    cross=np.einsum('abcdbf->acdf',out.reshape((2,)*6)).reshape(4,4)
    close(np.linalg.svd(cross,compute_uv=False).sum(),1)
    print("Partition, Gibbs input, two witnesses, cross norm and 120 pinching tests: OK")
    print("beta=1, Delta=log(3): C=0, R*=%.10f; unchanged H: R*=%.10f" %
          (c,vals[-1]))

def fluctuation(j):
    # Degenerate bath, coherences in the program, full block-conserving U.
    na,nr,nb=2+j%2,3,4
    beta=0.3+1.4*rng.random()
    ha=np.arange(na)
    hr=np.array([0,1,2])
    hb=np.array([0,0,1,2])
    energy=(ha[:,None,None]+hr[None,:,None]+hb[None,None,:]).ravel()
    n=energy.size
    V=np.zeros((n,n),complex)
    for e in np.unique(energy):
        group=np.where(energy==e)[0]
        V[np.ix_(group,group)]=unit(len(group))
    close(energy[:,None]*V,V*energy[None,:])
    pb=np.exp(-beta*hb)
    pb=pb/pb.sum()
    r=state(nr,1+j%3)
    p,S=np.linalg.eigh(r)
    mask=p>1.e-12
    p,S=p[mask],S[:,mask]
    x=state(na,1+j%na)
    init=np.kron(x,np.kron(r,np.diag(pb)))
    out=(V @ init @ dagger(V)).reshape(na,nr,nb,na,nr,nb)
    returned=np.einsum('ajbakb->jk',out)
    signal=np.einsum('aibcib->ac',out)
    q,T=np.linalg.eigh(returned)
    assert min(q)>0
    W=hr @ (np.diag(r)-np.diag(returned)).real+(ent(q)-ent(p))/beta
    d=ha @ (np.diag(signal)-np.diag(x)).real
    # Axis ordering of the record statistic is (out signal, j, b', in signal, i, b).
    Y=(beta*(hb[None,None,None,:]-hb[None,:,None,None])
       +np.log(q)[:,None,None,None]-np.log(p)[None,None,:,None])
    Y=Y[None,:,:,None,:,:]
    def record(X,final):
        lam,W0=np.linalg.eigh(X)
        left=np.kron(final,np.kron(T,np.eye(nb)))
        right=np.kron(W0,np.kron(S,np.eye(nb)))
        amp=(dagger(left) @ V @ right).reshape(final.shape[1],nr,nb,na,len(p),nb)
        return (abs(amp)**2 * lam[None,None,None,:,None,None] *
                p[None,None,None,None,:,None] * pb)
    dist=record(x,np.eye(na))
    close(dist.sum(),1.)
    close((dist*Y).sum(),beta*(d-W))
    close(dist.sum(axis=(0,2,3,4,5)),q)
    # Change the input, keeping the very same return eigenbasis and q.
    X=state(na,1+j%na)*rng.random()
    rank=1+j%na
    weighted=record(X,unit(na)[:,:rank])*np.exp(Y)
    assert weighted.sum()<=np.linalg.eigvalsh(X)[-1]*rank+1.e-11
    if len(p)==nr:
        close((record(np.eye(na),unit(na)[:,:rank])*np.exp(Y)).sum(),rank)

def decoder():
    # Two noncommuting position tests, arbitrary coherent input, no branch sampling.
    b=np.array([1.,0.,0.,1.])/sqrt(2)
    P=np.outer(b,b)
    P0=np.kron(P,np.eye(2))
    swap=np.eye(8).reshape((2,)*6).transpose(0,2,1,3,4,5).reshape(8,8)
    P1=swap @ P0 @ swap
    assert np.linalg.norm(P0 @ P1-P1 @ P0)>0.1
    T=np.zeros((16,16))
    T[:8,:8],T[:8,8:]=P0,P1
    U,_,W=np.linalg.svd(T)
    polar=U @ W
    close(dagger(polar) @ polar,np.eye(16))
    close(np.einsum('aibi->ab',P.reshape((2,)*4))/2,np.eye(2)/4)
    for j,Pj in enumerate((P0,P1)):
        Pi=(P1,P0)[j]
        for _ in range(16):
            z=unit(8)[:,0]
            v=np.kron(np.eye(2)[j],z)
            rhs=np.linalg.norm(z-Pj @ z)**2+np.linalg.norm(Pi @ Pj @ z)**2
            close(np.linalg.norm(v-dagger(T) @ T @ v)**2,rhs)
            assert np.linalg.norm(polar @ v-T @ v)**2<=rhs+1.e-11
        joint=np.kron(P,np.eye(2)/2)
        if j: joint=swap @ joint @ swap
        close(np.trace(joint @ Pj),1)
        close(np.trace(joint @ Pj @ Pi @ Pj),.25)

def clocks(n,m):
    # The copied-X dilation, integer input gap one, zero B,E energies.
    A=2**n
    h=np.array([bin(i).count("1") for i in range(A)])
    V=np.array([[1.]])
    for _ in range(n):
        V=np.kron(V,np.array([[1.,1.],[1.,-1.]])/sqrt(2))
    # Compress |b,b> to one label b without tracing either component.
    f=np.sqrt(2/(m+1))*np.sin(pi*np.arange(1,m+1)/(m+1))
    close(f[1:] @ f[:-1], np.cos(pi/(m+1)))
    shifted=np.array([np.pad(f,(v,n-v)) for v in h])
    W=(V[:,None,:]*shifted.T[None,:,:]).reshape(-1,A)
    close(W.T @ W,np.eye(A))
    for x in range(A):
        pos=np.nonzero(shifted[x])[0]
        close(pos,h[x]+np.arange(m))
    close(shifted[0] @ shifted[-1],f[n:] @ f[:-n])
    target=(V[:,None,:]*shifted[0][None,:,None]).reshape(-1,A)
    assert np.linalg.norm(W-target,2)<=pi*n/(m+1)+1.e-11
    grid=np.arange(m)
    for L in (1.2,3.7,9.):
        # Exact finite Gaussian average and direct spectral SLD QFI.
        gap=grid[:,None]-grid[None,:]
        xi=np.outer(f,f)*np.exp(-gap**2/(2*L*L))
        t,B=np.linalg.eigh(xi)
        inbasis=B.T @ (grid[:,None]*B)
        sums=t[:,None]+t[None,:]
        diffs=t[:,None]-t[None,:]
        use=sums>1.e-12
        FI=2*np.sum((diffs[use]*inbasis[use])**2/sums[use])
        vis=np.trace(xi,offset=n)
        close(vis,(shifted[0] @ shifted[-1])*np.exp(-(n/L)**2/2))
        assert n*n*vis**2/(1-vis**2)<=FI+1.e-8
        assert FI<=L**2+1.e-8

if __name__=="__main__":
    qubits()
    for i in range(48):
        fluctuation(i)
    print("48 energy-conserving unitary tests of the mean and exponential moment: OK")
    decoder()
    print("Polar decoder: 32 noncommuting tests and two false-position weights: OK")
    for n in range(1,5):
        for m in (10,17,33):
            clocks(n,m)
    print("12 shifted dilations and 36 mixed-clock QFI checks: OK")
    print("Finite checks passed. The general and asymptotic arguments require review.")
