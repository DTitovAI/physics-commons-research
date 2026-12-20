"""Optional floating-point reconstruction of the physical protocol."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

a = 0.923071
b = 0.924471
eta = 0.900064790147
I = np.eye(3, dtype=complex)
J = np.eye(2, dtype=complex)
pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
def xyz(row):
    u, v = row[0]/1e6, row[1]/1e6
    return np.array([2*u, 2*v, 1-u*u-v*v])/(1+u*u+v*v)
def proj(v):
    return np.outer(v, v.conj())
def spin(r):
    return (J+np.einsum('k,kij->ij', r, pauli))/2
def ray(r):
    A = spin(r)
    j = 0 if A[0,0].real > 1.e-12 else 1
    return A[:,j]/np.sqrt(A[j,j].real)
def coords(T):
    return np.r_[T.real.flatten(), T.imag.flatten()]
def choose(columns, goal):
    res = linprog(np.zeros(len(columns)), A_eq=np.vstack([np.ones(len(columns)), columns.T]),
                  b_eq=np.r_[1., goal], bounds=(0, None), method='highs',
                  options={'primal_feasibility_tolerance':1.e-9})
    if not res.success or res.x.min() < -1.e-10:
        raise ArithmeticError(res.message)
    return [(k, p) for k, p in enumerate(res.x) if p > 1.e-13]

A, B, C = [np.array(list(map(xyz, L))) for L in json.loads(
    Path(__file__).with_name('nets.json').read_text())]
north = np.array([0., 0., 1.])
v = B[0] - north
B = B - 2*np.outer(B @ v, v)/(v @ v)
pivots = [I[:,0]]
for r in A:
    T = np.column_stack([I[:,0], np.r_[0, ray(r)]])
    pivots.extend(T @ ray(z) for z in B[1:])
columns = np.array([coords(proj(x)) for x in pivots])
# The binary postprocessings give two constant differences and signed axes.
binary = [J, -J] + [s*(2*spin(c)-J) for c in C for s in (1,-1)]
effects = np.array([coords(y) for y in binary])
def frame(q):
    S = I-proj(q)
    U = []
    for v in S.T:
        for u in U:
            v = v - u*np.vdot(u,v)
        if np.linalg.norm(v) > 1.e-9:
            U.append(v/np.linalg.norm(v))
        if len(U) == 2:
            break
    return np.column_stack(U)
def simulate(V):
    P = [proj(x) for x in V.T]
    out = np.zeros((3,3,3), complex)
    tuples, mass = [], 0.
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        X = P[j]-P[k]
        for h, prob in choose(columns, coords(a*P[i]+(1-a)*I/3)):
            q = pivots[h]
            Q, T = proj(q), frame(q)
            # Compute from the compression, independently of the affine formula.
            L = T.conj().T @ X @ T
            Y = L - np.trace(L)*J
            assert max(abs(np.linalg.eigvalsh(Y))) < 1+1.e-9
            for l, p in choose(effects, coords(b*Y)):
                axis = 0 if l < 2 else (l-2)//2
                R = T @ spin(C[axis]) @ T.conj().T
                H = T @ spin(-C[axis]) @ T.conj().T
                labels = (j,j) if l == 0 else (k,k) if l == 1 else (j,k) if l%2 == 0 else (k,j)
                weight = p*prob/3
                triple = np.zeros_like(out)
                triple[i] = Q
                triple[labels[0]] += R
                triple[labels[1]] += H
                tuples.append(triple)
                out += weight*triple
                mass += weight
    assert abs(mass-1) < 1.e-8
    target = eta*np.array(P)+(1-eta)*I/3
    # Use the first two matrices only, since the sum is fixed.
    compact = choose(np.array([coords(t[:2]) for t in tuples]), coords(target[:2]))
    out2 = sum(p*tuples[i] for i, p in compact)
    err = max(np.max(abs(out-target)), np.max(abs(out2-target)))
    return err, len(tuples), len(compact)

def complete(q):
    return np.column_stack([q, frame(q)])
rng = np.random.default_rng(1741)
examples = [I, np.fft.fft(I)/np.sqrt(3), complete(pivots[132]),
            complete(np.array([0.,1.,1j])/np.sqrt(2))]
for _ in range(16):
    u, _ = np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))
    examples.append(u)
results = [simulate(V) for V in examples]
err = max(x for x, n, k in results)
print('targets', len(results), 'pivots', len(pivots), 'binary axes', len(C))
print('worst absolute effect entry error', float(err))
print('maximum number of nonzero mixture terms observed', max(n for x,n,k in results))
print('maximum compressed terms observed', max(k for x,n,k in results))
assert err < 1.e-8
