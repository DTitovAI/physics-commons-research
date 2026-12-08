"""Independent finite checks accompanying the analytic result. Python 3, NumPy."""
import math
import numpy as np

def check(a,b,eps=8e-12):
    assert np.max(np.abs(np.asarray(a)-np.asarray(b))) < eps

def path(L):
    n = np.arange(1,L)
    A = np.diag(np.ones(L-2),1)
    A = A + A.T
    phi = (2/L)**.5 * np.array([0.,1.,0.,-1.])[n%4]
    c = L//2
    return A, phi, (n>c)*1., (n-c)/L

def spin(L):
    """Full spin basis, including forbidden configurations. Bits start at 1."""
    N = L-2
    c = L//2
    dim = 2**N
    H = np.zeros((dim,dim))
    diag = np.zeros(dim)
    obs = np.zeros(dim)
    for s in range(dim):
        x = [1] + [(s>>(j-1))&1 for j in range(1,N+1)] + [0]
        diag[s] = sum(x[1:-1])-N/2
        obs[s] = x[c-1]*x[c]
        H[s,s] += x[c-1]*(1-x[c])
        for j in range(1,N+1):
            if x[j-1] and not x[j+1]:
                H[s^(1<<(j-1)),s] += 1.
        for j in range(1,N-2):
            if x[j+1]==0 and x[j+2]==1:
                H[s^(9<<(j-1)),s] += 1+.02*j
                H[s,s] += (1-.01*j)*(-1.)**(x[j]+x[j+3])
    check(H,H.T)
    A,phi,O,D = path(L)
    U = np.eye(dim)[:,2**np.arange(0,N+1)-1]
    A[c-1,c-1] += 1.
    check(H @ U,U @ A)
    check(H @ U @ phi,0.)
    check(diag[:,None]*U,L*U*D)
    check(obs[:,None]*U,U*O)
    check(np.mean(obs),.25)
    check(np.trace(H)/dim,.25)
    check(phi@(phi*O),.5)
    print('full spin space',dim,'wall states',L-1,'embedding, field, observable OK')

def resolvent(L):
    c=L//2
    p=4.
    a=np.arcsinh(p/(2*L))
    A,phi,O,D=path(L)
    B=A.copy()
    B[c-1,c-1]+=1.
    R0=np.linalg.inv(1j*p*np.eye(L-1)-L*A)
    R=np.linalg.inv(1j*p*np.eye(L-1)-L*B)
    # Direct resolvent and direct spectral decomposition, no differentiation rule
    # for eigenvectors or single-mode assumption.
    deriv=2*np.real((O*phi) @ R @ (D*phi))
    odd=np.arange(1,c,2)
    r=np.tanh(c*a)/(2*np.cosh(a))
    b=(-1)**(L//4)*np.sqrt(2/L)/(2*L*np.cosh(a)*np.cosh(c*a))
    s0=np.cosh(a*odd).sum()
    s1=np.cosh(a*odd) @ ((c-odd)/L)
    check(R0[c-1,c-1],-1j*r/L)
    check((O*phi) @ R0[:,c-1],-b*s0)
    check(R0[c-1,:] @ (D*phi),-2*b*s1)
    check(((O*phi) @ R0 @ (D*phi)).real,0.)
    check(deriv,4*L*b**2*s0*s1/(1+r*r))
    assert deriv>1/128
    local=2*np.real((O*phi) @ R @ (O*phi))
    check(local,2*L*b**2*s0**2/(1+r*r))
    assert local>1/64
    means=[]
    for eta in [1/32,3/64,1/16]:
        E,U=np.linalg.eigh(L*B+eta*np.diag(D))
        v=U.T @ phi
        coeff=v[:,None]*v[None,:]*(U.T @ (O[:,None]*U))
        dif=E[:,None]-E[None,:]
        mean=(coeff*(p*p/(p*p+dif*dif))).sum()-.5
        assert abs(mean-eta*deriv) <= eta**2/16+3e-13
        assert mean > 1/8192+math.exp(-12)
        means.append(mean)
    print('L=%3d  derivative %.9f  scaled local %.9f  min tested mean shift %.9f'%(L,deriv,local,min(means)))

def qi():
    # A classical mixture may have large variance and zero local Fisher information.
    rho=np.diag([.5,0,0,.5])
    V=np.diag([-2.,0,0,2.])
    X=np.array([[0.,1.],[1.,0.]])
    G=np.kron(X,np.eye(2))
    def F(v):
        p=np.diag(rho)
        d=p[:,None]-p[None,:]
        s=p[:,None]+p[None,:]
        return (2*d*d*np.abs(v)**2/np.where(s>0,s,1)).sum()
    check(np.trace(rho @ V @ V)-np.trace(rho @ V)**2,4.)
    check(F(V),0.)
    check(F(G),4.)
    print('reduced-state Fisher normalization and mixture example OK')

if __name__=='__main__':
    assert __debug__
    for L in (4,8,12):spin(L)
    for L in (4,8,12,16,32,64,128,256):resolvent(L)
    qi()
    print('Finite checks passed. See proof.md for the uniform statements and limits.')
