"""Illustrative finite checks. No finite sample here certifies the half-plane."""
import numpy as np
from numpy.linalg import norm, eigvalsh, eigh

sx = np.array([[0,1],[1,0]],complex)
sy = np.array([[0,-1j],[1j,0]])
sz = np.diag([1.,-1.])
T = (sz - 1j*sx)/2

def slab(w, m, k):
    shift = np.diag(np.ones(w-1),1)
    M = np.kron(shift,T)
    return M + M.conj().T + np.kron(np.eye(w),np.sin(k)*sy+(m+np.cos(k))*sz)

def chern(m, size):
    def unit(x,y):
        a = np.sin(x)*sx+np.sin(y)*sy+(m+np.cos(x)+np.cos(y))*sz
        return eigh(a)[1][:,0]
    kk = np.arange(size)*2*np.pi/size
    U = np.array([[unit(x,y) for y in kk] for x in kk])
    def link(s):
        z = (U.conj()*np.roll(U,-1,axis=s)).sum(axis=-1)
        assert abs(z).min()>.8
        return z/abs(z)
    p,q = link(0),link(1)
    return np.angle(p*np.roll(q,-1,0)*np.roll(p,-1,1).conj()*q.conj()).sum()/(2*np.pi)

def bdg(w,u,k):
    def block(k):
        return 78*np.eye(2*w) + slab(w,3,k) + 4*np.diag(abs(u)**2 * mask)
    B = 2*np.diag(u**2*mask)
    H = np.block([[block(k),B],[B.conj(),block(-k).conj()]])
    a,U = eigh(H)
    assert a.min()>74
    R = (U*np.sqrt(a))@U.conj().T
    J = np.diag(np.repeat([1.,-1.],2*w))
    freq,V = eigh(R@J@R)
    assert abs(freq).min()>74
    waves = np.linalg.solve(R,V)
    assert norm(J@H@waves-waves*freq)<1e-9
    return freq,waves/norm(waves,axis=0)

for N in (15,27):
    assert abs(chern(3,N))<1e-10
    assert abs(abs(chern(1,N))-1)<1e-10
print("PASS: lower-band Chern magnitudes 0 -> 1 on two meshes (decoupled particle blocks)")
for w in (14,23):
    mask = np.tile([0.,1.],w)
    u = mask.copy()
    A = slab(w,3,0.)
    for _ in range(30):
        u = (75*mask - A@u - 2*mask*abs(u)**2*u)/78
    assert norm(78*u+A@u+2*mask*abs(u)**2*u-75*mask)<1e-10
    assert 1e-4<abs(u-mask).max()<.02
    for dk in (-.3,.3):
        ev,V = bdg(w,u,np.pi+dk)
        gap = np.flatnonzero(abs(ev-80)<.6)
        assert len(gap)==2
        weights = (abs(V[:,gap].reshape(2,w,2,2)[:,:3])**2).sum(axis=(0,1,2))
        assert weights.max()>.98 and weights.min()<.02
        left = ev[gap[weights.argmax()]]
        assert .2<(left-80)*(-np.sign(dk))<.4
    print("PASS: width",w,"relaxed two-cut profile, real active spectrum and opposite left-edge offsets")
# Resonance miniature: +80 mode with the hole of a -80 mode.
J = np.diag([1.,1.,-1.,-1.])
C = np.eye(4)[[2,3,0,1]]
H = np.diag([80.,-80.,80.,-80.])
for amp in (.01,.0001,1e-6):
    pert = amp*np.eye(4)[[3,2,1,0]]
    assert np.allclose(C@pert.conj()@C,pert)
    roots = np.linalg.eigvals(J@(H+pert))
    assert abs(roots.imag.max()-amp)<1e-11
print("PASS: three particle-hole symmetric resonant perturbations with growth equal to coupling")
