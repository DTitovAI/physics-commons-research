"""Finite tests of the identities in proof.md. Python 3, NumPy.
No inference of a design property from Monte Carlo. Use normal assert settings.
"""
from itertools import product
import numpy as np

I, X, Y, Z = (np.array(A, dtype=complex) for A in
             ([[1,0],[0,1]], [[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]))


def kron(*ops):
    out = np.ones((1,1), complex)
    for a in ops:
        out = np.kron(out, a)
    return out


def fitted(A, d):
    # A acts on dimensions d and e. Compute both normalized HS factors.
    e = len(A)//d
    b = A.reshape(d,e,d,e).transpose(0,2,1,3).reshape(d*d,e*e)/np.sqrt(d*e)
    u, w, vh = np.linalg.svd(b, full_matrices=False)
    norms = []
    for j in np.flatnonzero(w > 1.e-10):
        norms.append(np.linalg.norm(u[:,j].reshape(d,d), 2) *
                     np.linalg.norm(vh[j].reshape(e,e), 2) * np.sqrt(d*e))
    return w[:len(norms)], np.array(norms)


def rotate(A, P, theta):
    U = np.cos(theta)*np.eye(len(A))+1j*np.sin(theta)*P
    return U@A@U.conj().T


def simulate(N):
    # Follow both rails by explicit site and velocity updates.
    def one(x):
        j, v = x
        if 1 <= j+v <= N:
            return (j+v, v)
        return (j,-v)
    def label(x):
        j, v = x
        return j if v == 1 else 2*N+1-j
    a = (N//2,1)
    pairs = [None]*N
    mult = [0]*N
    for r in range(2*N*N+N//4):
        a = one(a)
        for j in range(1,N):
            if pairs[j]:
                pairs[j] = tuple(one(one(x)) for x in pairs[j])
        i,v = a
        if i < N and v == 1:
            now = ((i,1),(i,-1))
            assert pairs[i] is None or pairs[i] == now
            pairs[i] = now
            mult[i] += 1
    assert a == (3*N//4,1)
    active = []
    for j in range(1,N):
        f,g = pairs[j]
        assert label(f) == 3*N//2-j
        assert label(g) == (3*N//2-3*j)%(2*N)+1
        assert mult[j] in (N,N+1) and f[0] > N//2
        if g[0] <= N//2:
            active.append(j)
    assert active == list(range(N//3+1,2*N//3+1))
    return active


def short_crossings(r):
    # Remove right conjugations and spectators. Order left endpoints, right
    # endpoints, slow probe. Choose distinct log tangent magnitudes.
    A = kron(*([I]*(2*r)+[X]))
    w = np.ones(1)
    for j in range(r):
        ops = [I]*(2*r)+[Z]
        ops[j] = ops[j+r] = Z
        phi = np.arctan(np.exp(-.19*2**j))
        A = rotate(A,kron(*ops),phi/2)
        w = np.kron(w,[np.cos(phi),np.sin(phi)])
    s, u = fitted(A,2**r)
    assert np.diff(s).max() < -1.e-6
    assert max(abs(s-np.sort(w)[::-1])) < 1.e-10
    assert max(abs(u-1)) < 1.e-10
    return len(u)


def branching():
    # Noncommuting, independently projected axes on 2+2 qubits.
    A = kron(I,I,X,I)
    axes = (kron(Z,I,Z,I),kron(X,Z,I,Z))
    assert np.allclose(axes[0]@axes[1],-axes[1]@axes[0])
    a,b = .27,.39
    A = rotate(rotate(A,axes[0],a),axes[1],b)
    s,u = fitted(A,4)
    wanted = [np.cos(2*a),np.sin(2*a)*np.cos(2*b),np.sin(2*a)*np.sin(2*b)]
    assert np.allclose(s,sorted(wanted,reverse=True)) and np.allclose(u,1)
    # Average the squared correlator over all nonidentity test labels.
    total = 0.
    for key in product(range(4),repeat=4):
        if not any(key):
            continue
        Q = kron(*[(I,X,Y,Z)[i] for i in key])
        B = A@Q
        total += (np.trace(B@B).real/16)**2
    h = sum(s**4)
    assert abs(total/255 - (h-(1-h)/255)) < 1.e-12
    return total/255


def controls():
    A = kron(I,I,X)
    A = rotate(rotate(A,kron(Z,I,Z),.20),kron(I,Z,Z),.09)
    s,u = fitted(A,4)
    assert len(s)==2 and s[0] > s[1] and abs(u[0]-u[1]) > .01
    # At a tie one can rotate paired Schmidt factors together.
    lhs = (kron(I,X)+kron(Z,Y))/np.sqrt(2.)
    rhs = (kron(I+Z,X+Y)+kron(I-Z,X-Y))/(2*np.sqrt(2.))
    assert np.allclose(lhs,rhs) and np.allclose(lhs@lhs,np.eye(4))
    for z in [-1,1]:
        L,R = (I+z*Z)/np.sqrt(2.),(X+z*Y)/np.sqrt(2.)
        assert np.isclose(np.linalg.norm(L,2)*np.linalg.norm(R,2),np.sqrt(2.))
    # Sizes divisible by 3 can merge fast endpoints.
    N = 12
    hits = [(3*N//2-3*j)%(2*N)+1 for j in range(1,N)]
    assert len(set(hits)) < N-1
    return sorted(u)


if __name__ == "__main__":
    print("NumPy",np.__version__)
    for N in (4,8,16,20,28,32,40):
        active = simulate(N)
        if N <= 8:
            print("Reduced dense calculation N=%d rank=%d, unit norms" %
                  (N, short_crossings(len(active))))
    for N in range(4,2001,4):
        if N%3 == 0:
            continue
        J = list(range(N//3+1,2*N//3+1))
        L = [(3*N//2-3*j)%(2*N)+1 for j in J]
        R = [3*N//2-j for j in J]
        assert len(set(L)) == len(set(R)) == len(J)
        assert all(x <= N//2 or x>3*N//2 for x in L)
        assert all(N//2 < x <= 3*N//2 for x in R)
    print("Reflected histories: 7 sizes. Projected labels: all allowed N through 2000.")
    print("Noncommuting axes: rank 3, unit norms. Mean squared OTOC %.10f" % branching())
    print("Projection-collision norms %.8f, %.8f. Tie and divisibility controls passed." %
          tuple(controls()))
