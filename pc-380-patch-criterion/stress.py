"""Small discrete Fourier diagnostics. This does not certify a continuum gap."""
import numpy as np
from itertools import product

rng = np.random.default_rng(314159)
n = 5
modes = np.array(list(product(range(-2,3), repeat=3)),float)
pts = modes/n
F0 = np.exp(-2j*np.pi*(modes @ pts.T))/np.sqrt(n**3)
def symbol(p):
    a, b, c = p
    cross = np.array([[0,-c,b],[c,0,-a],[-b,a,0]])
    zero = np.zeros((3,3))
    return np.block([[zero,-cross],[cross,zero]])

K, w, r = 1.5, .17, .12
idx = np.linalg.norm(modes,axis=1) <= K
keep = np.linalg.norm(pts,axis=1) < .49
Fk = np.kron(F0[idx][:,keep],np.eye(6))
L = np.zeros((len(Fk),len(Fk)))
for i,k in enumerate(modes[idx]):
    L[6*i:6*i+6,6*i:6*i+6] = symbol(k)
assert np.allclose(L,L.T)
assert np.linalg.matrix_rank(Fk) == len(Fk)
for trial in range(12):
    e = 1+.9*rng.integers(0,2,size=int(sum(keep)))
    W = np.stack((e,e,e,e*0+1,e*0+1,e*0+1),axis=1).reshape(-1)
    eta = 2*w*max(W)/K
    assert eta < 1
    gu = (Fk/W) @ Fk.conj().T
    gv = (Fk*W) @ Fk.conj().T
    mat = (1-eta)*L.T @ np.linalg.solve(gv,L)
    mat += (w*w-r*r)*np.linalg.inv(gu) - 2*w*L
    assert np.allclose(mat,mat.conj().T)
    x = rng.normal(size=len(Fk))+1j*rng.normal(size=len(Fk))
    y = L@x
    u = (Fk.conj().T@np.linalg.solve(gu,x))/W
    v = (Fk.conj().T@np.linalg.solve(gv,y))*W
    assert np.allclose(Fk@u,x) and np.allclose(Fk@v,y)
    cost = lambda a,b: (1-eta)*np.vdot(b,b/W)+(w*w-r*r)*np.vdot(a,a*W)-2*w*np.vdot(x,y).real
    assert np.allclose(cost(u,v),np.vdot(x,mat@x))
    # Unconstrained full-space optimizers need not have the required support.
    z = rng.normal(size=len(W))
    z = z - Fk.conj().T@np.linalg.solve(Fk@Fk.conj().T,Fk@z)
    assert np.linalg.norm(Fk@z)<1e-9 and cost(u+z,v+z).real>cost(u,v).real
    # High-shell estimate, including null directions.
    for p in modes[~idx]:
        a = rng.normal(size=6)+1j*rng.normal(size=6)
        b = symbol(p)@a
        assert abs(np.vdot(a,b))*np.linalg.norm(p) <= np.vdot(b,b).real+1e-9
        # Raw, unweighted full residual and cross term decomposition.
        assert np.isclose(np.linalg.norm(b-w*a)**2,
                          np.linalg.norm(b)**2+w*w*np.linalg.norm(a)**2-2*w*np.vdot(a,b).real)
print('Support-constrained Gram identities and null-space variations:',trial+1)
print('Tail trials:',(trial+1)*int(sum(~idx)))
for s in (.1,.5,1.,1.5,3.):
    z = np.linspace(-1,1,2002)[1:-1]
    # Independent azimuthal average over two transverse basis vectors.
    q = np.stack((s*np.sqrt(1-z*z),0*z,1+s*z),axis=1)
    projected = (q[:,0]**2+q[:,1]**2)/np.sum(q*q,axis=1)/2
    assert np.allclose(projected, s*s*(1-z*z)/(2*(1+s*s+2*s*z)))
print('Projected angular integrands:',5*len(z))
