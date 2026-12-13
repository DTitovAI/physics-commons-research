"""Unvalidated Galerkin illustration of the small-energy law. Never used for exclusion."""
import sys
import numpy as np
from scipy import linalg as la, special

def profiles(z,t):
    q=np.pi*(np.arange(108)+.5)
    d=1/40
    w=.1*(1+d**4*q**2/(4*(1-d*d/2)))*np.exp(-q*q/6400)
    b=(w*np.exp(-np.outer(t,q*q/500)))@np.cos(np.outer(q,z))
    h=(2*(-1.)**np.arange(len(q))/q*np.exp(-np.outer(100-t,q*q/500)))@np.cos(np.outer(q,z))
    return b,h

def solve(n,j,N,t,z,m,b,h,D):
    k=n/2
    dim=2*N+5
    idx=np.arange(dim)
    I=np.diag(1/(2*idx[:-1]+1),-1)-np.diag(1/(2*idx[1:]+1),1)
    P=np.polynomial.legendre.legvander(z,dim-1)
    s=np.eye(dim)[:,2+j:2*N+j+2:2]
    u=P@I@s
    f=P@I@I@s
    s=P@s
    B=np.linalg.inv(la.cholesky(u.T@(m*u)+k*k*f.T@(m*f)))
    u=u@B
    f=f@B
    s=s@B
    w=-1j*k*f
    # Normalized Neumann scalar basis.
    r=np.pi*(np.arange(N)+j/2)
    H=np.sqrt(2)*(np.sin if j else np.cos)(np.outer(z,r))
    wall=np.sqrt(2)*(-1.)**np.arange(N)
    if not j:H[:,0]=wall[0]=1
    U=1-z[:,None]**2
    A=-(s.T@(m*s)+2*k*k*u.T@(m*u)+k**4*f.T@(m*f))/500
    V=A-1j*k*(u.T@(m*U*u)+k*k*f.T@(m*U*f))+u.T@(m*2*z[:,None]*w)
    L=np.block([[V,w.conj().T@(m*H)],[np.zeros_like(V),-np.diag(r*r/500)-1j*k*(H.T@(m*U*H))]])
    d=7-j
    X=np.eye(2*N,d,dtype=complex)
    F=np.zeros((d,d),complex)
    dt=100/len(t)
    Bleft=H.T*m.T
    I=np.eye(N*2,dtype=complex)
    for l in range(len(t)):
        L[N:,:N]=-(Bleft*b[l])@w
        Y=la.solve(I-(dt/2)*L,X,assume_a='gen',check_finite=False)
        wt=w@Y[:N]
        qt=H@Y[N:]
        F-=dt*(wt.conj().T@(m*h[l,:,None]*qt))
        X=2*Y-X
    final=X[N:]
    row=wall@final
    null=la.null_space(row[None,:])
    assert null.shape[1]==d-1
    Z=H@final@null
    K=null.conj().T@(F+F.conj().T)@null-Z.conj().T@(m*Z/b[-1,:,None])
    return la.eigvalsh(K)[-1]/D,la.norm(row)

def main(N,nt):
    t=(np.arange(nt)+.5)*100/nt
    z,m=special.roots_legendre(max(144,4*N))
    m=m[:,None]/2
    b,h=profiles(z,np.r_[t,100.])
    D=float(np.sum(m[:,0]*(1-z*z)*b[-1])/2)
    assert .005<D<.026
    print('N, steps, denominator',N,nt,'%.12g'%D)
    print('n  constrained slopes even/odd    linear wall row norms even/odd')
    for n in range(1,9):
        a,x=solve(n,0,N,t,z,m,b,h,D)
        r,y=solve(n,1,N,t,z,m,b,h,D)
        print('%d   %.9g   %.9g    %.6g   %.6g'%(n,a,r,x,y),flush=True)
if __name__=='__main__': main(*map(int,sys.argv[1:]))
