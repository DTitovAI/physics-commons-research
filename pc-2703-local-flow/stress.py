"""Test noncommuting variance expansion, then the separated block witness."""
import numpy as np
rng=np.random.default_rng(2703)
def h(d):
    a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    return (a+a.conj().T)/(2*d)
def j(a,b):
    return (a@b+b@a)/2
def c(a,b):
    return a@b-b@a
for rep in range(48):
    H=h(7)
    X=[h(7) for _ in range(5)]
    J=h(5).real
    V=sum(J[i,k]*j(x,y) for i,x in enumerate(X) for k,y in enumerate(X))/2
    Z=[1j*c(H,x) for x in X]
    Y=[sum(a*x for a,x in zip(row,X)) for row in J]
    T=[sum(a*z for a,z in zip(row,Z)) for row in J]
    rhs=sum(j(j(c(x,z),y),u)+j(j(c(x,w),y),t)
        for x,y in zip(X,Y) for z,w,u,t in zip(Z,X,Y,T))
    assert np.linalg.norm(rhs-c(V,1j*c(H,V)))<1e-12
print("quadratic double commutator: 48 matrix checks pass")

# Permutation symmetry reduces each side to the Dicke basis.
for k in range(1,15):
    X=np.diag(np.sqrt(np.arange(1,k+1)*np.arange(k,0,-1)),1)
    X+=X.T.copy()
    coupling=(1/16)*k**(-2.25)
    V=coupling*np.kron(X,X)
    H=V+np.diag(np.add.outer(np.arange(k+1),np.arange(k+1)).ravel())
    e,u=np.linalg.eigh(H)
    a=u[:,0].reshape(k+1,k+1)
    odd=np.linalg.norm(a[1::2,1::2])**2
    p=np.linalg.svd(a,compute_uv=False)[0]**2
    assert e[1]-e[0]>0.87
    assert odd >= 0.1*(k*coupling)**2 and p <= 1-odd+1e-12
print("block parity, gap and leading Schmidt weight: 14 block sizes pass")

# Relative-form construction in the symmetric sector. The proof of (L)
# handles all sectors, including vectors outside the symmetric subspace.
for k in [1,2,3,5,7,12,22]:
    Sp=np.diag(np.sqrt(np.arange(1,k+1)*np.arange(k,0,-1)),-1)
    W=np.kron(Sp,Sp)/k
    W=W+W.T
    N=np.diag(np.add.outer(np.arange(k+1),np.arange(k+1)).ravel())
    assert np.linalg.eigvalsh(N+np.eye(len(N))-W)[0]>=-1e-10
    lam=1/16
    e,Q=np.linalg.eigh(N+lam*W)
    ground=Q[:,0]
    assert e[1]-e[0]>=1-2*lam and e[0]<=-lam**2/3
    X=Sp+Sp.T
    cov=ground@np.kron(X,X)@ground/k
    assert abs(cov-ground@W@ground)<1e-10 and cov<=-lam/3
print("relative form, collective covariance and gap: 7 sizes pass")
for d in range(1,9):
    for alpha in (2*d+0.01,2*d+1,3*d+0.1,4*d+9):
        p=8
        eps=d/(2*alpha-d)/2
        m=int(((p+1)*d+alpha+2*(1+d+2)/eps)/(alpha-2*d))+2
        assert ((p+1)*d+alpha+m*(2*d-alpha))*eps/2 < -1-d-2
        assert d+(2*eps)*(d-2*alpha)<1e-10
print("critical cutoff and jet order: 32 parameter checks pass")
