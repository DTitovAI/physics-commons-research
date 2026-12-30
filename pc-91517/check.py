"""Finite stress tests for the analytic proof. Python 3 and NumPy."""
import numpy as np
from itertools import product
from math import pi

rng = np.random.default_rng(91517)
normal = rng.standard_normal
def sym(x):
    return (x+x.T)/2
def eye(d):
    return np.eye(d)
def cov(u,c):
    return np.block([[u,u@c],[c@u,np.linalg.inv(u)+c@u@c]])
def tr(x):
    return np.trace(x)
def psd(x):
    return np.linalg.eigvalsh(sym(x))[0] >= -1e-7 * max(1,np.linalg.norm(x))
def check_seeds():
    # Quadrature after mapping the full real line to a bounded interval.
    points,weights=np.polynomial.legendre.leggauss(512)
    roots=np.tan(pi*points/2)
    weights=weights*pi/2*(1+roots**2)
    tot=0
    for n,k in [(1,3),(2,2),(4,2),(3,4)]:
        d=n*k
        for lam in (0.5,2.,8.):
            for rep in range(4):
                v=normal(n)
                v/=np.linalg.norm(v)
                Q=np.kron(eye(k),v[:,None])
                P=Q@Q.T
                M=np.kron(eye(k),sym(normal((n,n)))/np.sqrt(n))
                b=normal((d,d))
                U=.4*eye(d)+b@b.T/d
                C=sym(normal((d,d)))/np.sqrt(d)
                W=cov(U,C)
                V=cov(lam*eye(d),M)
                S=V+W
                K=np.linalg.inv(S)[d:,d:]
                D=eye(d)/lam+np.linalg.inv(U)
                Z=M-C-1j*D
                assert np.allclose(K,np.linalg.inv(Z).imag)
                assert psd(lam*eye(d)-K)
                T=np.linalg.inv(Q.T@np.linalg.inv(Z)@Q)
                assert np.linalg.eigvals(T).imag.max()<0
                # Integrate directly from the real covariance, independent of T.
                mats=(M-C)[None,:,:]+roots[:,None,None]*P
                cobs=np.linalg.inv(D+mats@np.linalg.inv(D)@mats)
                area=weights@np.trace(P@cobs,axis1=1,axis2=2)
                assert abs(area-pi*k)<2e-7
                for t in [-1.25,0.,.8]:
                    Kt=np.linalg.inv(cov(lam*eye(d),M+t*P)+W)[d:,d:]
                    assert np.allclose(Q.T@Kt@Q,np.linalg.inv(T+t*eye(k)).imag)
                # Finite differencing and true rank-deficient readout.
                for L,R in [(eye(2*d),W),(np.c_[sym(normal((d,d))),eye(d)],np.zeros((d,d)))]:
                    J=np.kron(eye(k),sym(normal((n,n))))
                    h=1e-5
                    diff=(cov(lam*eye(d),M+h*J)-cov(lam*eye(d),M-h*J))/(2*h)
                    S=L@V@L.T+R
                    U1=np.linalg.solve(S,L@diff@L.T)
                    U2=L[:,d:].T@np.linalg.solve(S,L[:,d:])
                    assert .5*tr(U1@U1)<=2*lam*tr(J@J@U2)+1e-7
                tot+=1
    return tot

def check_frames():
    count=0
    for sizes in [[1],[1,1],[3,1,2],[2,2,2],[1]*8]:
        m=sum(sizes)
        n=4*m
        for j in range(24):
            X=normal((n,m))
            if m>1 and j%2:
                X[:,1]=X[:,0]+1e-3*X[:,1]
            delta=0
            S=np.zeros((n,n))
            for a in sizes:
                Y=np.delete(X,np.s_[delta:delta+a],axis=1)
                delta+=a
                Q=np.linalg.qr(Y,mode='complete')[0][:,m-a:]
                S+=Q@Q.T
                v=Q[:,0]
                assert np.linalg.norm(np.outer(v,v)@Y)<1e-8
            bound=1/(np.linalg.norm(X)**2*tr(np.linalg.inv(X.T@X)))
            assert np.linalg.eigvalsh(S).min()>=bound-1e-12
            count+=1
    return count

def check_schedules():
    count=0
    for b in range(1,7):
        for length in range(1,7):
            for seq in product(range(1,b+3),repeat=length):
                blocks=[]
                for k in seq:
                    if not blocks or blocks[-1]+k>b:
                        blocks.append(k)
                    else:
                        blocks[-1]+=k
                assert sum(blocks)==sum(seq)
                assert all(x+y>b for x,y in zip(blocks,blocks[1:]))
                assert (len(blocks)-1)*b<=2*sum(seq)
                count+=1
    return count

if __name__=="__main__":
    print("NumPy",np.__version__)
    print("Seed, area and information tests:",check_seeds())
    print("Position frame tests:",check_frames())
    print("Whole-batch schedules:",check_schedules())
    print("PASS (finite diagnostics only)")
