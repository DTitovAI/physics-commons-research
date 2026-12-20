"""Independent small matrix checks. Python 3 with NumPy, no optimizer."""
import numpy as np
rng=np.random.default_rng(1086)
def adj(A):return A.conj().T
def rand(shape):return rng.normal(size=shape)+1j*rng.normal(size=shape)
def psd(A,tol=1e-8):
    assert np.linalg.norm(A-adj(A))<tol and np.linalg.eigvalsh(A).min()>-tol
def close(A,B,eps=2e-8):assert np.allclose(A,B,atol=eps,rtol=eps)
def recover(M,d,b):
    H=np.block([[M[i+j] for j in range(d+1)] for i in range(d+1)])
    val,U=np.linalg.eigh(H)
    good=val>1e-9
    E=np.sqrt(val[good])[:,None]*adj(U[:,good])
    E0=E[:,:b]
    A=E[:,:-b]
    B=E[:,b:]
    P=A @ np.linalg.pinv(A,rcond=1e-9)
    L=B @ np.linalg.pinv(A,rcond=1e-9)
    T=L+adj(L)-P @ L
    close(T,adj(T))
    close(T @ A,B)
    xs,V=np.linalg.eigh(T)
    ys=adj(E0) @ V
    for s in range(2*d+1):
        close((ys*xs**s) @ adj(ys),M[s])
    return xs,ys
for b,d,p,r in [(1,2,3,1),(2,2,3,2),(2,3,4,18),(3,2,3,17)]:
    xs=np.linspace(-1.,1.,r)
    q=lambda x:(x+1.3j)**d
    a=rand((b,r))
    y=a/q(xs)
    M=[(y*xs**s) @ adj(y) for s in range(2*d+3)]
    psd(np.block([[M[i+j] for j in range(d+2)] for i in range(d+2)]))
    xx,yy=recover(M,d,b)
    new=yy*q(xx)
    close(np.linalg.norm(new),np.linalg.norm(a))
    P=rand((p,d+1,2,b))
    def tangent(xs,a):
        cols=[sum((P[i,j] @ a)*(xs**j/q(xs)) for j in range(d+1)).reshape(-1) for i in range(p)]
        return np.stack(cols,axis=1)
    D=tangent(xs,a)
    Q=adj(D) @ D
    D2=tangent(xx,new)
    close(Q,adj(D2) @ D2)
    # Conjugate-copy construction and response.
    F=Q.real
    A=D @ np.linalg.inv(F)
    X=np.vstack((A,A.conj()))
    D0=np.vstack((D,D*0))
    Z=adj(D0) @ X
    V=adj(X) @ X
    close(Z.real,np.eye(p))
    close(V,2*np.linalg.inv(F))
    psd(np.block([[Q,Z],[adj(Z),V]]))
    print('b,d,p,initial,recovered',b,d,p,r,len(xx))
# Extra extension catches phantom fourth moment for any higher choices.
H=np.diag([1.,0.,1.])
psd(H)
assert np.linalg.det([[0,1],[1,10**5]])<0
# A singular complex Gram, real-identifiable but incompatible.
Q=np.array([[1,-1j],[1j,1]])
psd(np.block([[Q,Q],[Q,2*np.eye(2)]]))
assert np.linalg.eigvalsh(np.block([[Q,Q],[Q,np.eye(2)]])).min()<-0.1
print('Phantom moment and incompatible single-quadrature controls passed.')
