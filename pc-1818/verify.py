"""Reproduce finite checks in Sections 2-5. Not a test of a field theory."""
from fractions import Fraction
from itertools import combinations
import numpy as np

assert __debug__
rng = np.random.default_rng(1818)

def exact_rank(rows):
    a = [[Fraction(int(e)) for e in x.flat] for x in rows]
    r = 0
    for j in range(len(a[0])):
        p = next((i for i in range(r,len(a)) if a[i][j]), None)
        if p is None:
            continue
        a[p],a[r] = a[r],a[p]
        a[r] = [u/a[r][j] for u in a[r]]
        for i in range(r+1,len(a)):
            a[i] = [u-a[i][j]*v for u,v in zip(a[i],a[r])]
        r += 1
    return r

def bracket(a,b):
    return a@b-b@a

def boost_test():
    e = np.eye(5,dtype=int)
    metric = np.diag([1,-1,-1,-1,-1])
    def E(i,j):
        return np.outer(e[i],e[j])
    def K(i):
        return E(0,i)+E(i,0)
    def R(i,j):
        return E(i,j)-E(j,i)
    X = K(1)
    assert (X@e[4]==0).all()
    roots = []
    for j in (2,3,4):
        for sign in (-1,1):
            Y = K(j)+sign*R(1,j)
            assert (Y.T@metric+metric@Y==0).all()
            assert (bracket(X,Y)==sign*Y).all()
            roots.append(Y)
    assert exact_rank(roots)==6
    rows = roots+[bracket(u,v) for u,v in combinations(roots,2)]
    assert exact_rank(rows)==10
    print("Integer commutators and rational elimination: root rank 6, Lie rank 10")

def adj(t):
    return t.conj().T
def density(u):
    return np.outer(u,u.conj())
def vec(*shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)
def unit(n):
    v = vec(n)
    return v/np.linalg.norm(v)
def check(a,b):
    assert np.max(np.abs(a-b))<2e-11
def trace(t):
    return np.trace(t).real

def selective_test():
    count = 0
    for n in (2,3,5,8,13):
        I = np.eye(n)
        for _ in range(96):
            om = unit(n)
            q0 = I-density(om)
            k = vec(n,n)
            k /= 1.01*np.linalg.norm(k,ord=2)
            p = np.linalg.norm(k@om)**2
            assert 0<p<1
            q1 = I-density((k@om)/np.sqrt(p))
            a = vec(n,n+2)
            rho = a@adj(a)
            rho /= trace(rho)
            proj = q1@k
            check(proj@om,0)
            loss = q0@rho@q0
            check(proj@rho@adj(proj),proj@loss@adj(proj))
            assert -1e-12 <= trace(proj@loss@adj(proj)) <= trace(loss)+1e-12
            # The success projector kills coherent and drift terms identically.
            v = vec(n)
            drift = np.outer(om,v.conj())+np.outer(v,om.conj())
            check(proj@drift@adj(proj),0)
            # Centered stochastic coefficient selected as a function of the ray.
            H = a[:,:n]+adj(a[:,:n])
            H /= np.linalg.norm(H,ord=2)
            L = H + 0.4*np.vdot(om,H@om).real*density(om)
            mean = np.vdot(om,L@om).real
            noise = (L-mean*I)@om
            check(q0@noise,noise)
            check(trace(density(noise)),np.linalg.norm(L@om)**2-mean**2)
            z = unit(n)
            check(trace(q0@density(z)@q0),1-abs(np.vdot(om,z))**2)
            count += 1
    print(count,"projection, contraction, variance and jump identities passed")

def conditional_test():
    # A random operation B on the second factor commutes with a successful
    # filter on the first. Check both orders with no postselection renormalization.
    I = np.eye(2)
    for _ in range(120):
        om = unit(4)
        K = vec(2,2)
        K = np.kron(K/(1.01*np.linalg.norm(K,ord=2)),I)
        V,_ = np.linalg.qr(vec(2,2))
        B = np.kron(I,V)
        p = np.linalg.norm(K@om)**2
        phi = (K@om)/np.sqrt(p)
        q0,q1 = np.eye(4)-density(om),np.eye(4)-density(phi)
        right = q1@K@q0@density(B@om)@q0@adj(K)@q1
        left = p*q1@density(B@phi)@q1
        check(left,right)
    print("120 selective joint probabilities in both orders passed")
    # A deliberately order-sensitive toy changes a distant qubit only on
    # the filtered branch. At the vacuum the loss is zero. This is NOT a
    # candidate relativistic law or an example of universal no-signaling.
    om = np.array([1.,0,0,1])/np.sqrt(2)
    B = np.kron(I,np.array([[0,1],[1,0]]))
    for eps in (1.,.1,.01,.001):
        K = np.kron(np.diag([eps,0]),I)
        p = np.linalg.norm(K@om)**2
        phi = (K@om)/np.sqrt(p)
        loss = 1-abs(np.vdot(phi,B@phi))**2
        check(loss,1)
        check(loss*p,eps**2/2)
    print("Rare branch: conditional loss 1 with joint discrepancies down to 5e-7")

if __name__ == "__main__":
    boost_test()
    selective_test()
    conditional_test()
    print("PASS")
