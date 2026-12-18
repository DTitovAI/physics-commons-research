"""Internal checks. Python with NumPy. No files, network or random physical input."""
from fractions import Fraction as F
from itertools import permutations, product, combinations
import numpy as np

assert __debug__

def integer_tests():
    for q in range(2, 33):
        a = F(2*q, q*q+1)
        assert a/2 * (1+F(1,q*q)) == F(1,q)
        assert 0 < a < 1
    for t in range(2, 2049):
        k = (2*t-1).bit_length()
        d = 2**k
        assert d//2 < 2*t <= d
        beta = F(9,25)
        g = beta**(k-2)
        assert 1-F(t-1,d) >= F(1,2)
        assert F(4*t,d*d) <= F(1,2)
        h = 1/(2/g+16*t/beta)
        assert 0 < h <= g
        assert h/2 == 1/(4*F(25,9)**(k-2)+F(800*t,9))
        assert 1-h/g == F(1,2)+8*t*h/beta
    print("Exact constants checked for q through 32 and for qubit orders 2 through 2048.")

def words():
    # Restrict second moments to the quotient by the two constant words.
    edges = list(combinations(range(4),2))
    mat = []
    for i,j in edges:
        block = np.zeros((14,14),dtype=np.int64)
        for u in range(1,15):
            if (u>>i & 1) == (u>>j & 1):
                block[u-1,u-1] = 5
            else:
                for v in (u^(1<<i),u^(1<<j)):
                    if 0 < v < 15:
                        block[v-1,u-1] += 2
        mat.append(block)
    cnt = 0
    for length in [3,4,5]:
        for word in product(range(6),repeat=length):
            reach = {0}
            for _ in range(3):
                for idx in word:
                    if reach.intersection(edges[idx]):
                        reach.update(edges[idx])
            if len(reach) != 4:
                continue
            A = np.eye(14,dtype=np.int64)
            for idx in word + word[::-1]:
                A = mat[idx] @ A
            assert max(A.sum(axis=0))*25 <= 16*5**(2*length)
            cnt += 1
    print("Connected four-site words including repeats, exact doubled-word test passed.",cnt)

def haar_columns(columns):
    left,s,_ = np.linalg.svd(columns,full_matrices=False)
    return left[:,s>1.e-9]

def matched_pairs():
    # Build unnormalized insertions of one maximally entangled pair.
    for d,t in [(2,3),(4,3),(8,3),(8,4)]:
        powers = [d**k for k in range(t+1)]
        rest = np.arange(d**(t-1))
        idx = []
        for j in range(t):
            remap = rest%powers[j] + (rest//powers[j])*powers[j+1]
            idx.append(np.array([a*d**t + remap + a*powers[j] for a in range(d)]))
        # Retain only the first ket and the t bras. Each spectator is an identity.
        for i,j in combinations(range(t),2):
            pairs = np.intersect1d(idx[i].ravel(),idx[j].ravel(),return_indices=True)
            assert len(pairs[0]) == len(rest)
            assert all(np.array_equal(np.sort(a%len(rest)),rest) for a in pairs[1:])
    print("EPR cross-contractions give scaled permutation matrices, including d < t.")

def cycle_lengths(p):
    remain = set(range(len(p)))
    n = 0
    while remain:
        n += 1
        i = next(iter(remain))
        while i in remain:
            remain.remove(i)
            i = p[i]
    return n

def patch_test(t):
    # Construct each individual Haar subspace from its permutation Gram matrix.
    perms = list(permutations(range(t)))
    G = np.array([[2.**(cycle_lengths(tuple(p[b.index(i)] for i in range(t)))-t)
                  for b in perms] for p in perms])
    e,V = np.linalg.eigh(G)
    X = (V[:,e>1.e-9]*np.sqrt(e[e>1.e-9])).T
    xx = np.einsum("ip,jp->ijp",X,X)
    pair = haar_columns(xx.reshape(-1,len(perms)))
    whole = haar_columns(np.einsum("ijp,kp->ijkp",xx,X).reshape(-1,len(perms)))
    eye = np.eye(len(X))
    L,R = np.kron(pair,eye),np.kron(eye,pair)
    assert np.linalg.norm(L @ (L.T @ whole)-whole)<1e-8
    assert np.linalg.norm(R @ (R.T @ whole)-whole)<1e-8
    s = np.linalg.svd((L.T @ R) - (L.T @ whole) @ (whole.T @ R),compute_uv=False)[0]
    expected = 0.4 if t<4 else 0.5
    assert abs(s-expected)<1e-8
    if t==4:
        # Negative control for naive domain-wall coefficient contraction.
        coeff = np.linalg.solve(G*G, (G*G[0,:]).T)
        assert abs(np.sum(abs(coeff),axis=0).max()-54/35)<1.e-8
    print("Three-site overlap t =",t,"norm %.8f" % s)

def root_test():
    rnd = np.random.default_rng(8025)
    def draw(shape):
        z = rnd.normal(size=shape)+1j*rnd.normal(size=shape)
        return z/np.linalg.norm(z)
    def root(A):
        U,s,_=np.linalg.svd(A,full_matrices=False)
        return (U*s) @ U.conj().T
    for D,d in [(8,4),(12,3),(16,8)]:
        e = np.eye(D).reshape(-1)/np.sqrt(D)
        P = np.eye(D*D)-np.outer(e,e)
        Z = P/np.sqrt(D*D-1)
        h = D//d
        W = np.eye(d).reshape(-1)/np.sqrt(d)
        Fm = np.kron(np.outer(W,W),np.eye(h*h)).reshape(d,d,h,h,d,d,h,h)
        Fm = Fm.transpose(0,2,1,3,4,6,5,7).reshape(D*D,D*D)
        assert np.linalg.norm(Fm @ e-e)<1.e-12
        assert abs(np.linalg.norm(Fm @ Z)**2 - (h*h-1)/(D*D-1))<1.e-12
        for _ in range(5):
            A = P @ draw((D*D,7))
            B = A+1.e-4*draw(A.shape)
            X = root(A)
            assert np.linalg.norm(X-root(B))**2 <= 2*np.linalg.norm(A-B)**2+1.e-15
            U = np.linalg.qr(draw((D,D)))[0]
            op = np.kron(U,U.conj())
            R = np.linalg.qr(draw((7,7)))[0]
            Y = root(op @ A @ R)
            assert np.linalg.norm(Y-op @ X @ op.conj().T)<1.e-11
            assert np.linalg.norm(X @ e)<1.e-11
            assert np.linalg.norm(Fm @ Y) <= 1/d+np.linalg.norm(X-np.vdot(Z,X)*Z)+1.e-11
    print("Reduced-root covariance, singular inputs, local match and complement tests passed.")

integer_tests()
words()
matched_pairs()
for t in (2,3,4):
    patch_test(t)
root_test()
print("Finite diagnostics only. The proof is analytic.")
