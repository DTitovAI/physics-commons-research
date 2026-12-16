"""Finite cluster equations and auxiliary path. Python >=3.10 and NumPy."""
import numpy as np
from check import magnet

n = 6
M = 1 << n
col, edges = magnet(3, 2)
I = np.eye(M)
vac = I[:, 0]
H0 = np.zeros((M, M))
for s in range(M):
    for t, x in col(s).items():
        H0[t, s] = x/8
assert np.array_equal(H0, H0.T)
c = np.zeros((M, M, M))
for s in range(M):
    for t in range(M):
        if not s & t:
            c[s, s|t, t] = 1
num = np.array([np.diag([float((s>>i)&1) for s in range(M)]) for i in range(n)])
mask = np.array([[(s>>i)&1 for s in range(M)] for i in range(n)])
def connected(s):
    x = s & -s
    for k in range(n):
        for i, j in edges:
            pair = (1<<i) | (1<<j)
            if x & pair:
                x |= pair & s
    return x == s

hull = np.array([min(t.bit_count() for t in range(M)
                     if t & s == s and connected(t)) for s in range(M)])
# Include complex off-diagonal perturbations. Reuse the same seed-free field.
H = H0.astype(complex)
for i in range(n):
    z = 0.012+0.003j*(i-2)
    H -= 0.02*num[i]+z*c[1<<i]+z.conjugate()*c[1<<i].T
assert np.max(abs(H-H.conj().T)) < 1e-13

def exponential(A):
    ans, t = I, I
    for j in range(1, n+1):
        t = (t@A)/j
        ans = ans+t
    return ans

def sim(a):
    A = np.einsum('i,ijk->jk', a, c)
    phi = exponential(A)[:, 0]
    return exponential(-A)@(H@phi), phi

last = 1.
for K in (1, 2, 3):
    ix = np.where((hull>0) & (hull<=K))[0]
    assert len(ix) > 0
    A0 = H0[np.ix_(ix, ix)]
    a = np.zeros(M, complex)
    for step in range(40):
        v, phi = sim(a)
        if max(abs(v[ix])) < 2e-14:
            break
        a[ix] -= np.linalg.solve(A0, v[ix])
    assert step < 39
    residual = v.copy()
    residual[0] = 0
    residual[ix] = 0
    strength = max(mask@abs(residual))
    assert 0 < strength < last
    last = strength
    R = np.einsum('i,ijk->jk', residual, c)
    ket = phi/np.linalg.norm(phi)
    assert np.linalg.norm(H@ket-v[0]*ket-R@ket)<1e-12
    # A Hermitian part need not reproduce the required orthogonal column.
    wrong = (R-R.conj().T)@ket/2
    wrong -= np.vdot(ket, wrong)*ket
    assert np.linalg.norm(wrong)>1e-11
    print("cutoff", K, "variables", len(ix), "root residual %.6g" % strength)
    Qdelta = np.einsum('is,s,skl->ikl', mask, a, c)
    for time in (0., .25, .5, .75, 1.):
        Q = num-time*Qdelta
        G = sum(q.conj().T@q for q in Q)
        for q in Q:
            assert np.max(abs(q@q-q))<1e-12
            for p in Q:
                assert np.max(abs(q@p-p@q))<1e-12
        r = max(sum(np.linalg.norm(q@p.conj().T-p.conj().T@q,2)
                    for j,p in enumerate(Q) if i!=j) for i,q in enumerate(Q))
        ev = np.linalg.eigvalsh(G)
        assert abs(ev[0])<1e-12 and ev[1]>=1-r-1e-12 and r<.5
    assert np.linalg.norm(G@ket)<1e-12
    # Exact one-column repair in a global basis. Locality requires the proof.
    w = R@ket
    w -= np.vdot(ket,w)*ket
    F = np.outer(w,ket.conj())+np.outer(ket,w.conj())
    assert np.linalg.norm((H-F)@ket-np.vdot(ket,H@ket)*ket)<1e-12
print("auxiliary gap, non-Hermitian residual and repair tests passed")
