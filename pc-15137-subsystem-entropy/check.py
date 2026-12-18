"""Reproducible small-matrix checks. These are not interval bounds."""
import numpy as np
from numpy.linalg import eigh, eigvalsh, norm

tr = lambda a: np.trace(a).real
kron = np.kron
I = np.eye(2,dtype=complex)
X = np.array([[0,1],[1,0]],complex)
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1.,-1.])
F = np.array([X,Y,Z])/np.sqrt(2)
A = np.array([kron(f,I) for f in F])
beta = 1.14
h = .6*Z+.17*X
K = kron(.25*X+.31*Z,I)+1.4*kron(X,X)+.73*kron(Y,Z)-.21*kron(Z,Y)
B = kron(I,h)
H = B+K

def root(a, inverse=False):
    w,u = eigh(a)
    v = np.sqrt(np.maximum(w,0))
    if inverse:
        v = np.divide(1.,v,out=np.zeros_like(v),where=w>1e-12)
    return (u*v) @ u.conj().T

def entropy(q):
    x = eigvalsh(q)
    x = x[x>0]
    return -x @ np.log(x)

def ex(a):
    x,u = eigh(a)
    p = np.exp(x-x[-1])
    return (u*(p/p.sum())) @ u.conj().T

def marg(q,d,keep=0):
    # first or last factor of dimension d
    n = len(q)//d
    if keep==0:
        return q.reshape(d,n,d,n).trace(axis1=1,axis2=3)
    return q.reshape(n,d,n,d).trace(axis1=0,axis2=2)

def dist(a,b):
    return np.abs(eigvalsh(a-b)).sum()/2

gb = ex(-beta*h)
def physical(q,ham=H):
    e = tr(q @ ham)-tr(gb @ h)
    s = entropy(q)-entropy(gb)
    return np.array([e,s,beta*e-s])

def covariance(G,D):
    x,u = eigh(G)
    p = np.exp(x-max(x))
    p /= p.sum()
    dx = x[:,None]-x
    L = np.broadcast_to(p,dx.shape).copy()
    np.divide(p[:,None]-p,dx,out=L,where=abs(dx)>1e-12)
    T = u.conj().T @ np.array(D) @ u
    T -= (np.diagonal(T,axis1=1,axis2=2) @ p)[:,None,None]*np.eye(len(p))
    return np.einsum('aij,bij,ij->ab',T.conj(),T,L).real

def solve(rho,steps,bend=0.,bath=B,interaction=K):
    # Two paths to the same endpoint, one with a detour.
    p,u = eigh(rho)
    y0 = (u*np.log(p)) @ u.conj().T
    y = np.array([tr(f @ y0) for f in F])
    d = bend*kron(X+Y,Z-X)
    def vector(t,z):
        ctrl = t*interaction+t*(1-t)*d
        G = np.tensordot(z,A,1)-beta*(bath+ctrl)
        cov = covariance(G,[*A,interaction+(1-2*t)*d])
        return beta*np.linalg.solve(cov[:3,:3],cov[:3,3])
    dt = 1/steps
    for j in range(steps):
        t = j*dt
        v = vector(t,y)
        w = vector(t+dt/2,y+dt*v/2)
        a = vector(t+dt/2,y+dt*w/2)
        b = vector(t+dt,y+dt*a)
        y += dt*(v+2*w+2*a+b)/6
    G = np.tensordot(y,A,1)-beta*(bath+interaction)
    q = ex(G)
    mu = min(eigvalsh(marg(q,2)))
    lower = mu/(1+(norm(y)/np.sqrt(2)+beta*norm(interaction,2))/np.sqrt(mu))
    cov_min = min(eigvalsh(covariance(G,A)))
    assert lower < cov_min+1.e-12
    return q,dist(marg(q,2),rho),cov_min,lower

def repair(q,rho):
    sigma = marg(q,2)
    delta = dist(sigma,rho)
    w,u = eigh(rho-sigma)
    M = sigma+(u*w.clip(min=0)) @ u.conj().T
    t = root(rho) @ root(M,True)
    L = kron(t,I)
    part = L @ q @ L.conj().T
    rem = rho-marg(part,2)
    bathrem = marg(q-part,2,1)
    out = part+kron(rem/tr(rem),bathrem) if tr(rem)>1.e-13 else part
    assert min(eigvalsh(out))>-1.e-12
    assert dist(marg(out,2),rho)<1.e-12
    assert dist(marg(out,2,1),marg(q,2,1))<1.e-12
    assert dist(out,q)<np.sqrt(delta)+delta/2+1.e-12
    return dist(out,q)

def lift(x,j,n):
    return kron(np.eye(4**j),kron(x,np.eye(4**(n-j-1))))

def replicas(rho,ref):
    for n in range(1,5):
        lam = n**.75
        total = sum(lift(H,j,n) for j in range(n))
        penalty = np.zeros_like(total)
        for f,a in zip(F,A):
            m = sum(lift(a,j,n) for j in range(n))/n
            c = m-tr(f @ rho)*np.eye(len(total))
            penalty += c @ c
        q = ex(-beta*total-n*lam*penalty)
        gamma = marg(q,4)
        delta = dist(marg(gamma,2),rho)
        b = beta*(tr(gamma @ H)-tr(gb @ h))-entropy(q)/n+entropy(gb)
        a = b+lam*tr(q @ penalty)
        assert a <= ref+lam*(2-tr(rho @ rho))/n+1.e-9
        assert physical(gamma)[2]+lam*2*delta**2 <= a+1.e-9
        print('N %d, trace distance %.8f, penalized minus limiting cost %.9f' %
              (n,delta,a-ref))

def surface():
    # Solve a scalar equal-energy equation along an off-axis source.
    for h0,v in [(.33,.77),(.44,2.3)]:
        ham = h0*(kron(Z,I)+kron(I,Z))+v*kron(X,X)
        def state(x,z):
            return ex(kron(x*X+z*Z,I)-beta*ham)
        ref = state(0.,0.)
        def en(x,z):
            return tr(ham @ (state(x,z)-ref))
        eps = 1.e-5
        pos = (en(0,eps)-en(0,-eps))/(2*eps)
        E = np.sqrt(4*h0*h0+v*v)
        se,ce = np.sinh(beta*E),np.cosh(beta*E)
        sv,cv = np.sinh(beta*v),np.cosh(beta*v)
        pred = (2*h0/E)*(E+E*ce*cv-v*se*sv)/(ce+cv)**2
        assert pred>0 and abs(pred-pos)<1.e-8
        x = .035
        low,high = -.05,.05
        assert en(x,low)<0<en(x,high)
        for _ in range(54):
            z = (low+high)/2
            if en(x,z)>0: high=z
            else: low=z
        alt = state(x,z)
        gap = entropy(ref)-entropy(alt)
        floor = 2*dist(marg(ref,2),marg(alt,2))**2
        assert gap >= floor > 1.e-5 and abs(en(x,z))<1.e-13
        print('v/h %.3g, energy residual %.3g, entropy gap %.8g, lower bound %.8g' %
              (v/h0,abs(en(x,z)),gap,floor))

def main():
    assert norm(B @ K-K @ B)>1
    omega = ex(-beta*H)
    eq = marg(omega,2)
    eq2,res,_,_ = solve(eq,120)
    print('equilibrium reconstruction distance %.5g, residual %.5g' % (dist(eq2,omega),res))
    assert dist(eq2,omega)<1.e-8
    rho = (I+.32*X-.23*Y+.56*Z)/2
    q,res,small,low = solve(rho,128)
    alt = solve(rho,128,.8)[0]
    print('off-equilibrium residual %.5g, two-path discrepancy %.5g' % (res,dist(q,alt)))
    assert max(res,dist(q,alt))<2.e-8
    print('response minimum %.8f, lower bound %.8f' % (small,low))
    print('U, excess entropy, cost',physical(q).round(9).tolist())
    assert physical(q)[2]-physical(omega)[2] >= 2*dist(rho,eq)**2-1.e-8
    zero = solve(rho,24,interaction=kron(.25*X+.31*Z,I))[0]
    assert dist(zero,kron(rho,gb))<1.e-11
    # Negative control. Cancel the bare system field but omit the
    # interaction part of the source correction in an interacting model.
    p,u = eigh(rho)
    free = (u*np.log(p)) @ u.conj().T+beta*(.25*X+.31*Z)
    wrong = ex(kron(free,I)-beta*H)
    missed = dist(marg(wrong,2),rho)
    print('uncorrected interaction residual %.7g' % missed)
    assert missed>.01
    psi = np.array([1.,1j])/np.sqrt(2)
    iso = kron(psi[:,None],I)
    pure = np.outer(psi,psi.conj())
    target = iso @ ex(-beta*iso.conj().T @ H @ iso) @ iso.conj().T
    assert dist(marg(target,2),pure)<1.e-12
    print('correction distances mixed %.7g, pure %.7g' % (repair(omega,rho),repair(omega,pure)))
    near = .001*I+.998*pure
    q0,d,_,_ = solve(near,192)
    print('nearly pure residual %.5g, distance to pure extension %.6g' % (d,dist(q0,target)))
    assert d < 5.e-8 and dist(q0,target)<.05
    replicas(rho,physical(q)[2])
    surface()
    print('PASS: finite checks only')

if __name__=='__main__':
    main()
