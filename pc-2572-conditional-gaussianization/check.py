"""Finite cross-checks for the monitored Gaussian criterion. Python and NumPy."""
from math import exp, sqrt, sin, cos, tanh, sinh, cosh, pi
import numpy as np

def check(x,y,tol=2e-9):
    np.testing.assert_allclose(x,y,atol=tol,rtol=tol)
def wick(X,v):
    return np.vdot(v,X @ v)
def exponential(X):
    z,u=np.linalg.eigh(X)
    return (u*np.exp(1j*z)) @ u.conj().T

def fock():
    # A complex reference effect catches a missing transpose.
    d=15
    a=np.diag(np.sqrt(np.arange(1,d)),1)
    q,p=(a+a.T)/sqrt(2),(a-a.T)/(1j*sqrt(2))
    r=.25
    ps=tanh(r)**np.arange(d)
    ps=ps/np.linalg.norm(ps)
    psi=np.diag(ps).ravel()
    pure=np.outer(psi,psi)
    F=np.eye(d)+.3*p
    F=F @ F.conj().T
    def reduce(F,rho):
        return np.einsum('ba,iajb->ij',F,rho.reshape((d,)*4))
    expected=ps[:,None]*F.T*ps[None,:]
    check(reduce(F,pure),expected)
    assert np.linalg.norm(reduce(F.T,pure)-expected)>.1
    # Verify the first-order correction on an actual squeezed state at u=1.
    V=np.eye(2)*cosh(2*r)/2
    K=sinh(2*r)/2*np.diag([1.,-1.])
    M=K.T @ np.linalg.solve(V,K)
    xi=np.array([.7,-.31])
    eta=np.array([.82,.55])
    Q=lambda x:x[0]*q+x[1]*p
    W=np.kron(exponential(Q(xi)),exponential(Q(eta)))
    chi=exp(-.5*(xi @ V @ xi+eta @ V @ eta)-xi @ K @ eta)
    check(wick(W,psi),chi)
    I=np.eye(d)
    H=[np.kron(I,-p),np.kron(I,q)]
    L=[np.kron(Q(np.linalg.solve(V,K[:,j])),I) for j in range(2)]
    # Trace dual: pass each commutator onto the tested Weyl operator.
    part=0j
    corr=0j
    for j in range(2):
        J=W @ H[j]-H[j] @ W
        part+=.5j*wick(J @ L[j]+L[j] @ J,psi)
        for k in range(2):
            corr+=M[j,k]*wick(J @ H[k]-H[k] @ J,psi)
    check(part+corr,-(xi @ K @ eta)*chi,2e-8)
    check(corr,(eta @ M @ eta)*chi,2e-8)
    assert abs(corr)>.04
    # The input transform in (17) for a loss channel implemented in Fock space.
    from math import comb
    lam=.73
    def loss(A):
        out=np.zeros_like(A,dtype=complex)
        for j in range(d):
            k=np.arange(j,d)
            B=np.zeros((d,d))
            B[k-j,k]=[sqrt(comb(int(l),j)*lam**(l-j)*(1-lam)**j) for l in k]
            out+=B @ A @ B.T
        return out
    actual=np.trace(exponential(Q(xi)) @ loss(expected))
    test=exp(-(1-lam)*(xi @ xi)/4)*np.trace(exponential(sqrt(lam)*Q(xi)) @ expected)
    check(actual,test,2e-8)
    print('Fock probe: transpose, Weyl derivative, loss transform OK. Omitted quadratic term error %.6f'%abs(corr))

def Riccati():
    # Coupled two-mode test with a nondiagonal drift and noncommuting Gramian.
    n=4
    s=6.
    P=np.diag([1.1,1.5,1.2,1.8])
    C=np.array([[.31,0.,0.,0.],[0.,.09,0.,.14]])
    W=np.array([[0,1.],[-1.,0.]])
    O=np.kron(np.eye(2),W)
    A=-1.1*np.eye(4)+np.kron(np.array([[0,.43],[-.43,0]]),np.eye(2))
    Q=C.T @ C
    D=P @ Q @ P-A @ P-P @ A.T
    drift=A-P @ Q
    # D minus a vacuum damping bath and the monitored back action is positive.
    assert np.linalg.eigvalsh(D-1.1*np.eye(4)-O @ Q @ O.T/4).min()>0
    K0=sqrt(s*s-.25)*np.diag([1,-1,1,-1])
    G=np.block([[s*np.eye(n),K0],[K0,s*np.eye(n)]])
    omega=np.kron(np.eye(2),O)
    Y=np.vstack((G,np.eye(n,2*n),np.zeros((n,2*n))))
    def rhs(Y):
        R=Y[:8,:8]
        E=Y[8:12,:n]
        Z=np.zeros_like(Y)
        Z[:n,:8]=A @ R[:n,:]
        Z[:8,:n]+=R[:,:n] @ A.T
        Z[:n,:n]+=D
        Z[:8,:8]-=R[:,:n] @ Q @ R[:n,:]
        Z[8:12,:n]=drift @ E
        Z[12:,:n]=E.T @ Q @ E
        return Z
    h=.001
    for i in range(3000):
        a=rhs(Y)
        b=rhs(Y+h*a/2)
        c=rhs(Y+h*b/2)
        e=rhs(Y+h*c)
        Y=Y+h*(a+2*b+2*c+e)/6
        if i in [49,199,599,999,1999,2999]:
            E=Y[8:12,:n]
            J=Y[12:,:n]
            U=s*np.eye(n)-P
            X=E @ np.linalg.inv(np.eye(n)+U @ J)
            V=P+X @ U @ E.T
            K=X @ K0
            R=s*np.eye(n)-K0.T @ J @ np.linalg.solve(np.eye(n)+U @ J,K0)
            check(Y[:8],np.block([[V,K],[K.T,R]]))
            assert np.linalg.eigvalsh(Y[:8]+.5j*omega).min()>-2e-9
            assert np.linalg.eigvalsh(R-K.T @ np.linalg.solve(V,K)).min()>-2e-9
            # All coherent records averaged after the same filter displacement.
            X0=K @ np.linalg.inv(K0)
            e0=0.001
            alt=V-(s-.5)*X0 @ X0.T
            assert np.linalg.eigvalsh(alt+.5j*omega[:n,:n]).min()>-2e-9
            pulses=X0*np.sqrt(2*e0)
            parts=np.diag(pulses.T @ np.linalg.solve(V,pulses))
            ell2=np.trace(K.T @ np.linalg.solve(V,K))
            assert np.max(parts)>=ell2*2*e0/(n*(s*s-.25))-1e-12
            j=np.argmax(parts)
            unit=np.linalg.solve(V,pulses[:,j])/np.sqrt(parts[j])
            check(unit @ V @ unit,1)
            assert 0 < unit @ alt @ unit <= 1+1e-12
            if i==599:
                wrong=E @ np.linalg.inv(np.eye(n)+J @ U) @ K0
                assert np.linalg.norm(K-wrong)>.001
    print('Coordinate pulses meet the low-energy lower estimate at all 6 times.')
    print('Joint Riccati and Gramian forms agree at 6 times. Reversing the matrix order fails.')

def witnesses():
    s=1.7
    lam=.7
    k=.43
    T=25
    root=sqrt(lam**2+4*k**2)
    v=(lam+root)/(4*k)
    check(2*lam*v+k-4*k*v*v,0)
    assert v*k/(2*lam)>=.25
    check(lam-4*k*v,-root)
    vq=s*exp(2*lam*T)+k*(exp(2*lam*T)-1)/(2*lam)
    obs=(s*s-.25)*exp(2*lam*T)/vq
    check(obs,(s*s-.25)/(s+k/(2*lam)))
    # The reference cosine gives a positive normalized nonnormal density.
    grid=np.linspace(-10,10,10001)
    g=np.exp(-grid**2/2)/sqrt(2*pi)
    dx=grid[1]-grid[0]
    ref=s
    c=sqrt(obs)
    assert c*c<ref
    residual=[]
    for phase in np.linspace(0,2*pi,31):
        law=g*(1+.5*exp(-.5*(ref-c*c))*np.cos(phase+c*grid))/(1+.5*exp(-.5*ref)*cos(phase))
        check(dx*law.sum(),1.)
        mean=dx*(grid @ law)
        var=dx*((grid-mean)**2 @ law)
        normal=np.exp(-.5*(grid-mean)**2/var)/sqrt(2*pi*var)
        residual.append(.5*dx*abs(law-normal).sum())
    assert min(residual)>.01
    print('Unobserved expansion: squared normalized term %.6f, minimum grid TV to moment-matched normal %.6f'%(obs,min(residual)))
    # In QND observation the unscaled second cross entry persists.
    for t in (1.,1e3,1e8):
        ell2=(s*s-.25)*(1/(s*(1+4*k*s*t))+1/(s+k*t))
        assert ell2*t<(s*s-.25)*(1/(4*k*s*s)+1/k)
    assert ell2<1.e-6
    print('QND normalization check passed.')

if __name__=='__main__':
    fock()
    Riccati()
    witnesses()
