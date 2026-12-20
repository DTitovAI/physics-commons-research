"""Independent floating direct construction at the center, with numpy only."""
import numpy as np
from itertools import product
from functools import reduce

x,y,z,p,r,s = np.array([.89726562907008457, 1.0609647216664732, -4.184039743521684,
                        .2509174544314464,147.0759191583826,13.725000530910189])
I = np.eye(2,dtype=complex)
P = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
def dag(M):
    return M.conj().T
def mat(a):
    return (I-1j*sum(t*b for t,b in zip(a,P)))/np.sqrt(1+np.dot(a,a))
def filt(A):
    return ((np.sqrt(1.5)+np.sqrt(.5))*I+(np.sqrt(1.5)-np.sqrt(.5))*A)/2

bell = np.stack([a.flatten() for a in (I,*P)],axis=1)/np.sqrt(2)
rho = (bell*np.array([.70,.05,.15,.10]))@dag(bell)
F = np.kron(filt(P[0]),filt(P[1].T))
eff, out, tau = [np.zeros_like(rho) for _ in range(3)]
frames = []
for prob,U in [(p,mat([-1.5,x,y])),(1-p,mat([4,-.6,z]))]:
    for V in (I,*P):
        Q = U@V
        T = np.kron(Q,Q.conj())
        K = np.sqrt(prob/4)*F@T
        eff += dag(K)@K
        out += K@rho@dag(K)
        tau += prob/4*T@rho@dag(T)
        R = (dag(bell)@T@bell)[1:,1:]
        assert np.linalg.norm(R.imag)<1e-12 and abs(np.linalg.det(R)-1)<1e-12
        frames.append(R.real)
def verify(name,Y):
    err = np.linalg.norm(Y)
    assert err < 1.e-11
    print(name,'residual < 1e-11')
verify('completeness',eff-np.eye(4))
verify('filtered output',out-F@tau@F)
verify('top overlap',(dag(bell)@tau@bell)[0,0]-.7)
A,B = frames[0],frames[4]
L = np.cross(A.T,B.T)
G = L.T@np.diag([r,s,-1])@L
verify('dual relation',np.array([G[0,2],G[1,2],G[0,0]-G[2,2],G[1,1]-G[2,2]]))
def pt(X):
    return X.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
for name,M in [('input',rho), ('output',out)]:
    assert abs(M.trace()-1)<1.e-12 and np.linalg.eigvalsh(M).min()>0
    assert np.linalg.eigvalsh(pt(M)).min() < 0
    print(name,'spectrum',np.round(np.linalg.eigvalsh(M),8))
    print(name,'min PT eigenvalue %.8f'%np.linalg.eigvalsh(pt(M)).min())
for base in frames:
    Z = [np.outer(*(T-base)[:2]).ravel() for T in frames if T is not base]
    assert np.linalg.svd(Z,compute_uv=False).min()>.05
print('All 8 tangent tests have rank 7 at numerical precision.')
