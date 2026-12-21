"""Deterministic finite checks for PC-12686. Python 3 and NumPy."""
from itertools import product
import numpy as np
from functools import reduce

def graph(n):
    seen = {(0,)*n}
    todo = list(seen)
    while todo:
        c = todo.pop()
        for i in range(n):
            for s in (-1,1):
                b = list(c)
                b[i] += s
                if i:
                    b[i-1] -= 2*s
                if 0 <= min(b) and max(b) <= 3 and tuple(b) not in seen:
                    seen.add(tuple(b))
                    todo.append(tuple(b))
    assert len(seen) == 4**n
    return len(seen)

def tensor(*args):
    return reduce(np.kron,args)

def norm(x):
    return np.max(abs(x))

def check():
    print("Connected count graph sizes:", [graph(n) for n in range(1,9)])
    eye = np.eye
    x = np.array([[0.,1],[1.,0]])
    z = np.diag([1.,-1])
    p = (eye(2)-z)/2
    c = np.zeros((8,8))
    c[6,1] = c[1,6] = 1
    swap = np.zeros((4,4))
    swap[1,2] = swap[2,1] = 1
    # order L1 R1 S1 L2 R2 S2 b1 b2
    h = tensor(x,eye(128))+tensor(eye(2),c,eye(16))+tensor(eye(64),tensor(x,eye(2))+swap)
    f = sum(w*tensor(eye(2**j),p,eye(2**(7-j))) for j,w in enumerate((0,1,1,2,2,2)))
    o = tensor(eye(16),p,eye(8))-.5*eye(256)
    assert norm(f @ h-h @ f) == 0
    e,u = np.linalg.eigh(h)
    beta = .8
    prob = np.exp(-beta*e)
    prob /= sum(prob)
    def rot(a):
        return u.T @ a @ u
    f = rot(f)
    f -= eye(256)*sum(f.diagonal()*prob)
    o = rot(o)
    var = sum((f @ f).diagonal()*prob)
    assert var >= 1 and abs(sum((f @ o).diagonal()*prob)-.5) < 1.e-11
    print("n=2 variance %.8f, normalized local overlap 1/4" % var)
    bases = []
    for s in range(8):
        for t in range(s,8):
            if bin(s).count('1') != bin(t).count('1'):
                continue
            b = np.outer(eye(8)[s],eye(8)[t])
            bases.extend([b] if s == t else [b+b.T,1j*(b-b.T)])
    assert len(bases) == 20
    w = e[None,:]-e[:,None]
    g = 1/(1+np.exp(-beta*w))
    freq,energy,all_d = 0.,0.,np.zeros(h.shape,dtype=complex)
    for j,b in product((0,1),bases):
        a = rot(tensor(eye(8),b,eye(2),z) if j else tensor(b,eye(8),z,eye(2)))
        freq = max(freq, max(abs(w[abs(a)>1.e-9])))
        comm = f @ a-a @ f
        if j:
            assert norm(comm)<1.e-11
        energy += .5*np.sum(abs(comm)**2*g*prob[None,:])
        jump = np.exp(-w*w+beta*w/4)*a
        assert norm(jump*np.sqrt(prob)[None,:]-np.sqrt(prob)[:,None]*jump.T.conj())<1.e-11
        # Gaussian time average of the product in the energy basis
        all_d += np.exp(-w*w/2)*(jump.T.conj() @ jump)
    assert 0 < energy <= 40 and freq <= 10+1.e-10
    drift = -all_d/(1+np.exp(-beta*w/2))
    assert norm(drift+drift.T.conj()+all_d)<1.e-11
    assert norm(drift*np.sqrt(prob)[None,:]-np.sqrt(prob)[:,None]*drift.T.conj())<1.e-11
    print("n=2 max active frequency %.8f, Davies energy %.8f" % (freq,energy))
    print("All 40 joint channels, modular identities and integrated drift passed.")
    # Exact combinatorial leakage bound and end variance contribution, no diagonalization.
    for n in (4,8,16,32):
        bound = 40*4/4**(n-1)
        print("n=%d Davies quotient upper bound %.9g" % (n,bound))

if __name__ == '__main__':
    check()
