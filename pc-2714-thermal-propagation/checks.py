"""Finite, complex-matrix diagnostics for the thermal argument. Requires NumPy."""
import numpy as np
from itertools import product

def tr(a):
    return np.trace(a).real

def op(a):
    return np.linalg.norm(a,2)

def hs(a):
    return np.linalg.norm(a,'fro')

def fmat(a,f):
    d,u = np.linalg.eigh((a+a.conj().T)/2)
    return (u*f(d))@u.conj().T

def power(a,p):
    return fmat(a,lambda x:x**p)

def onsite(i,p,n=5):
    out = np.ones((1,1))
    for j in range(n):
        out = np.kron(out,p if j==i else np.eye(2))
    return out

def test(alpha,beta):
    n = 5
    x,y,z = [list(map(lambda i:onsite(i,pauli),range(n))) for pauli in
             [np.array([[0.,1],[1,0]]), np.array([[0.,-1j],[1j,0.]]), np.diag([1.,-1.])]]
    A,B = x[0],y[-1]
    H0 = sum(.17*y[i]+(.07*i-.13)*z[i] for i in range(n))
    H0 = H0+sum((.45*x[i]@y[j]-.18*z[i]@x[j])/(j-i)**alpha
                for i in range(n) for j in range(i+1,n) if (i<2)==(j<2))
    ids = [(i,j) for i in range(2) for j in range(2,n)]
    c = {(i,j):.41*(-1)**i/(j-i)**alpha for i,j in ids}
    H = H0+sum(c[i,j]*x[i]@z[j] for i,j in ids)
    def gibbs(h):
        m = fmat(h,lambda v:np.exp(-beta*v))
        return m/tr(m)
    rho,sigma = gibbs(H),gibbs(H0)
    I = np.eye(2**n)
    W = sum((-1)**i*z[i] for i in range(n))
    R = power(rho,.5)
    lnr = fmat(rho,np.log)
    tol = 1e-9
    assert op(W@H-H@W) > .05
    for t in (-.47,-.16,.29,.71):
        d = fmat(W,lambda v:np.exp(.5*t*v))
        inv = np.linalg.inv(d)
        M = tr(d@rho@d)
        sig,om = d@rho@d/M,R@d@d@R/M
        press = np.log(tr(fmat(lnr+t*W,np.exp)))
        cost = tr(H@(sig-om))
        ce = tr(sig@(H-(d@H@inv+inv@H@d)/2))
        assert abs(cost-ce)<tol and np.log(M) <= press+beta*ce+tol
        assert press <= np.log(M)+tol
    X = sum(c[i,j]*(x[i]-tr(sigma@x[i])*I)@(z[j]-tr(sigma@z[j])*I) for i,j in ids)
    assert abs(tr(sigma@X))<tol
    P = fmat(X,lambda v:np.asarray(abs(v)>.93*op(X),float))
    s = .11
    comp = op(power(sigma,-s)@power(rho,s))
    assert tr(P@rho) <= comp**2*tr(P@sigma)**(2*s)+tol
    Hc = H-X+fmat(X,lambda v:np.clip(v,-.26,.26))
    u = hs((H-Hc)@R)
    assert u>1e-3
    for t in (.13,.87,1.35):
        U,T = [fmat(h,lambda v:np.exp(-1j*t*v)) for h in [H,Hc]]
        assert hs((U-T)@R)<=t*u+tol and hs((U-T).conj().T@R)<=t*u+tol
        def commutator(V):
            a = V.conj().T@A@V
            return a@B-B@a
        Y = commutator(U)-commutator(T)
        root = power(rho,.25)
        assert hs(root@Y@root)**2 <= (hs(Y@R)**2+hs(Y.conj().T@R)**2)/2+tol
        K = A@U@B@U.conj().T
        Q = U.conj().T-T.conj().T
        e = hs(Q@R)
        assert 0<e<1
        assert hs(Q@K@R) <= e**.5+2*op(power(rho,-s)@K@power(rho,s))*e**s+tol

if __name__ == "__main__":
    for a,b in product([2.05,2.43,2.94],[.1,1.,2.8]):
        test(a,b)
    print("Nine 5-site noncommuting systems, 36 tilts and 27 real-time samples passed.")
    print("Checked energy identity, pressure inequalities, centered cut, transfer,")
    print("Duhamel for both signs, a product insertion and symmetric norm comparison.")
