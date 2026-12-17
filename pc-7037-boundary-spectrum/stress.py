"""Numerical falsification attempts, independent small amplitudes and controls."""
import numpy as np
from itertools import product
Q = np.ones((4,4))
w = np.array([2,1,1,1])
B = np.array([Q/8, np.diag([0.,0.,1/64,1/64]), np.outer(w,w)/16, Q])
B[1,0,1] = B[1,1,0] = 0.5
B[3] -= B[:3].sum(axis=0)
for L in (3,4):
    labels = np.array(list(product(range(4),repeat=L)))
    h = labels[:,None,:]
    b = labels[None,:,:]
    amp = np.sqrt(B[b,np.roll(h,1,axis=2),h]).prod(axis=2)/2**L
    p = (amp**2).sum(axis=0)
    assert abs(p.sum()-1)<2e-14 and p.min()>0
    # Reduced metric on either side loses off-diagonal entries to the copies.
    for i,word in enumerate(labels):
        assert abs(p[i] - np.trace(np.linalg.multi_dot(list(B[word])))/4**L)<1e-14
    # Non-neighbor horizontal letters have disjoint hidden inputs on the 4-cycle.
    if L==4:
        joint = p.reshape([4]*4).sum(axis=(1,3))
        assert np.max(abs(joint-np.outer(joint.sum(axis=1),joint.sum(axis=0))))<1e-14
    # Unitary change of the density basis.
    rng = np.random.default_rng(L)
    U = np.linalg.qr(rng.normal(size=(len(p),len(p))))[0]
    H = (U*(-np.log(p)))@U.T
    energies = np.linalg.eigvalsh(H)
    assert abs(energies[-1]-energies[-2]-np.log(np.sort(p)[1]/p.min())) < 1e-11
    if L==3:
        assert energies[-1]-energies[-2] >= L*np.log(4)-np.log(2)-1e-11
print("Copied amplitudes, separation, normalization and arbitrary basis: passed")

# Remove the swap, or make the hidden transition strictly positive.
for L in (3,5,9,15):
    A = np.diag([.5,.5,1/64,1/64])
    assert np.trace(np.linalg.matrix_power(A,L)) > .5**L
    t = B.copy()
    t[1] += Q/256
    t[3] -= Q/256
    assert t.min()>0 and np.all(t.sum(axis=0)==1)
    # A single letter replacement now costs at most a fixed factor.
    p = np.linalg.matrix_power(t[1],L-1)
    y = np.array([np.trace(p@x) for x in t])
    assert y.max()/y.min() <= t.max()/t.min()+1e-10
print("Identity and strictly positive perturbation controls: passed")
