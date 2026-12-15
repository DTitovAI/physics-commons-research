"""Supplementary small-matrix checks, NumPy. No benchmark witness files."""
from itertools import product
from functools import reduce
import numpy as np

if not __debug__:
    raise SystemExit("Enable assertions")
rng=np.random.default_rng(8401203)
dag=lambda a:a.conj().T
tr=lambda a:np.trace(a).real
norm2=lambda a:np.vdot(a,a).real
kron=lambda *x:reduce(np.kron,x)
paulis=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
def rv(*shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)
def unit(x):
    return x/np.linalg.norm(x)
def root(a):
    x,U=np.linalg.eigh(a)
    assert min(x)>-1e-9
    return (U*np.sqrt(np.maximum(0,x)))@dag(U)
def ld(m,A):
    v,W=np.linalg.eigh(m)
    assert min(v)>0
    w=np.broadcast_to(v,A.shape[-2:])
    ratio=(w-w.T)/(w+w.T)
    K=np.ones_like(ratio)
    np.divide(np.arctanh(ratio),ratio,out=K,where=np.abs(ratio)>1e-10)
    return W@((dag(W)@A@W)*(2*K/(w+w.T)))@dag(W)
def entropy(A):
    v=np.linalg.eigvalsh(A)
    assert min(v)>-1e-9
    v=v[v>0]
    return -np.dot(v,np.log(v))
def letters(q,tp,u):
    p=[1-2*q,q,0,q] if tp else [(1-q)**2,q*(1-q),q*q,q*(1-q)]
    return dag(np.stack([np.sqrt(x)*(P@u) for x,P in zip(p,paulis) if x>0],axis=1))
def data(m,t):
    p=np.exp(rng.uniform(-6,0,m))
    p/=p.sum()
    r=np.stack([unit(rv(m)) for _ in range(m)])
    if t%3==0:
        r[1]=np.exp(1.3j)*r[0]
    if t%3==1:
        r=np.array([unit(r[0]+.0005*a) for a in r])
    if t%3==2:
        r[1]=unit(r[0]+.0001*r[1])
    return p,r
def fields(V,r):
    m,b=len(V),V[0].shape[1]
    W=sum(np.kron(z.conj()[None,:],v) for z,v in zip(r,V))
    A=dag(W)@W
    M=A.reshape(m,b,m,b).trace(axis1=0,axis2=2)
    h=(r@dag(r))
    d2=np.maximum(0,1-abs(h)**2)
    X=np.array([[dag(v)@u for u in V] for v in V])
    S=sum(X[i,i] for i in range(m))
    assert np.allclose(M,np.einsum('ij,ijab->ab',h,X))
    return A,M,h,d2,X,S
def tangent(A,M):
    m=len(A)//len(M)
    L=ld(kron(np.eye(m),M),A)
    return tr(M)-tr(A@L)

def transverse(t):
    m=3+t%4
    b=2+t%3
    p,r=data(m,t)
    # Isometric inclusions sharing a small common component.
    tau=.12/(m-1)
    V=[]
    for i in range(m):
        v=unit(rv(b,b))*np.sqrt(p[i])
        W=np.zeros(((m+1)*b,b),complex)
        W[:b]=np.sqrt(tau)*v
        W[b*(i+1):b*(i+2)]=np.sqrt(1-tau)*v
        V.append(W)
    A,M,h,d,X,S=fields(V,r)
    z=tr(M)
    assert z*(entropy(A/z)-entropy(M/z))>=tangent(A,M)-1e-9
    def energies(R):
        R2=root(R)
        I=sum(d[i,j]*tr(X[i,i]@R@X[j,j]@R) for i,j in product(range(m),repeat=2))
        J=sum(d[i,j]*norm2(R2@X[i,j]@R2) for i,j in product(range(m),repeat=2))
        return I,J
    P=list(product(range(m),repeat=4))
    for a in [1e-6,.1,10]:
        R=np.linalg.inv(M+a*np.eye(b))
        R0=np.linalg.inv(S+a*np.eye(b))
        R1=kron(np.eye(m),R)
        T=tr(M@R@M@R)-tr(A@R1@A@R1)
        Y=X@R
        expanded=np.einsum('ijab,klba->ijkl',Y,Y)
        co=np.einsum('ij,kl->ijkl',h,h)-np.einsum('il,kj->ijkl',h,h)
        assert abs((co*expanded).sum()-T)<1e-9
        assert all(abs(co[i,j,k,l])<=np.sqrt(d[i,j]*d[k,l])+np.sqrt(d[i,l]*d[k,j])+1e-7 for i,j,k,l in P)
        I,J=energies(R)
        I0,J0=energies(R0)
        assert T>=I/2-m*m*J-1e-9
        assert np.sqrt(I0)<=2*(np.sqrt(I)+m*np.sqrt(J0))+1e-8
        assert T>=I0/16-3*m*m*J0-1e-9

def pairs(V,d):
    m,b=len(V),V[0].shape[1]
    Gram=dag(np.hstack(V))@np.hstack(V)
    probs=abs(root(Gram).reshape(m,b,m,b))**2
    probs=probs.sum(axis=(1,3))
    W=np.zeros((m,m))
    spec=[np.linalg.eigh(dag(v)@v) for v in V]
    for i,j in product(range(m),repeat=2):
        if i==j: continue
        a,U=spec[i]
        bval,Y=spec[j]
        x=abs(dag(U)@dag(V[i])@V[j]@Y)**2
        W[i,j]=min((x*a[:,None]**(s-1)*bval[None,:]**(-s)).sum() for s in np.linspace(0,1,17))
    assert probs.sum()-np.trace(probs)<=4*W.sum()+1e-8
    return (d*probs).sum()

def physical(t):
    m=3+t%3
    p,r=data(m,t)
    tp=t%2
    q=rng.uniform(.115,.145)
    U=[unit(rv(2)) for _ in range(m)]
    single=[letters(q,tp,u) for u in U]
    V=[np.sqrt(x)*kron(u,u) for x,u in zip(p,single)]
    A,M,h,d,X,S=fields(V,r)
    z=tr(M)
    assert z*(entropy(A/z)-entropy(M/z))>=tangent(A,M)-1e-8
    e=pairs(V,d)
    # Antisymmetric and symmetric receiver sectors, including the residual loss.
    a=np.array([0,1,-1,0])/np.sqrt(2)
    b=np.array([[1,0,0,0],[0,1,1,0],[0,0,0,1]],float).T
    b[:,1]/=np.sqrt(2)
    Ap,Mp,*_=fields([v@a[:,None] for v in V],r)
    Am,Mm,*_=fields([v@b for v in V],r)
    assert abs(tangent(A,M)-tangent(Ap,Mp)-tangent(Am,Mm))<1e-8
    if z>=.5 and z<=2:
        assert tangent(Am,Mm)>=-m*(6+9*m*(2+np.log(201)))*e-1e-9
    for i,j in product(range(m),repeat=2):
        u=single[i]
        v=single[j]
        normdet=np.sqrt(np.linalg.det(dag(u)@u).real*np.linalg.det(dag(v)@v).real)
        area=abs(np.linalg.det(dag(u)@v))/normdet
        assert abs(area-abs(np.vdot(unit(V[i]@a),unit(V[j]@a))))<1e-9
        qi=np.linalg.qr(u)[0]
        qj=np.linalg.qr(v)[0]
        angle=np.linalg.norm(dag(qi)@qj,2)
        dist=max(0,1-abs(np.vdot(U[i],U[j]))**2)
        if tp:
            assert abs(angle-1)<1e-9
        else:
            assert angle<=np.exp(-dist/200)+1e-10

def conditional(t):
    m=3+t%4
    p,r=data(m,t)
    d=np.maximum(0,1-abs(r@dag(r))**2)
    np.fill_diagonal(d,0)
    q=rng.uniform(.115,1/6)
    a=(1-3*q)/(1-q)
    words=rng.integers(0,2,size=(m,5))
    if t%2==0:words[1]=words[2]
    num=0.
    den=np.zeros((m,m))
    for bits in product(range(2),repeat=5):
        law=q**sum(bits)*(1-q)**(5-sum(bits))
        x=words[:,np.array(bits)==0]
        gram=a**np.count_nonzero(x[:,None,:]!=x[None,:,:],axis=2)
        reps=[]
        for i in np.argsort(-p):
            if not any(gram[i,j]==1 for j in reps): reps.append(i)
        H=gram[np.ix_(reps,reps)]
        assert np.linalg.eigvalsh(H).min()>=(1-a)**(m-1)-1e-9
        G=root(H*np.sqrt(np.outer(p[reps],p[reps])))
        for i in range(m):
            k=next(l for l,j in enumerate(reps) if gram[i,j]==1)
            num+=law*p[i]*(d[i,reps]@abs(G[k])**2)/p[reps[k]]
        den+=law*gram**2
    true=(q+(1-q)*a*a)**np.count_nonzero(words[:,None,:]!=words[None,:,:],axis=2)
    assert np.max(abs(den-true))<1e-10
    assert num<=(2+2*m/(1-a)**(m-1))*(d*np.minimum.outer(p,p)*den).sum()+1e-8

for t in range(180):
    transverse(t)
    physical(t)
    conditional(t)
print("Transverse: 180 families with 3 to 6 rays, 540 resolvent tests.")
print("Physical: 180 cases, two Pauli laws, receiver sectors and environment estimates.")
print("Conditional: 180 ensembles, 5760 masks, including collisions and unequal weights.")
