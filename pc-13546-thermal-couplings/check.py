"""Finite diagnostic tests only. Python 3 and NumPy. No input files."""
import itertools
import numpy as np

I = np.eye(2, dtype=complex)
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])
Z = np.diag([1., -1.])
def kron(a,b,c):
    return np.kron(np.kron(a,b),c)
def comm(a,b):
    return a @ b - b @ a
def assert_small(a, tol=2e-10):
    assert float(np.max(np.abs(a))) < tol

paulis = [kron(X,Z,I),kron(I,X,Z),kron(I,I,X),kron(Z,I,I),kron(I,Y,I)]
support = [{0,1},{1,2},{2},{0},{1}]
coef = [.75, -.49, .28, -.63, .4]
terms = [v*p for v,p in zip(coef,paulis)]
H = sum(terms)
A = kron(Y,I,I)
beta = 1.41
D,U = np.linalg.eigh(H)
rho = (U * np.exp(-beta*D)) @ U.conj().T
rho /= rho.trace()
probes = [kron(*p) for p in itertools.product([I,X,Y,Z],repeat=3)]
def alpha(K,A,t):
    e,Q = np.linalg.eigh(K)
    W = (Q*np.exp(1j*t*e)) @ Q.conj().T
    return W @ A @ W.conj().T

# Gaussian integrals by exact characteristic function, for all B simultaneously.
def tests(K,A,c,sign=1):
    e,Q = np.linalg.eigh(K)
    w = e[:,None]-e[None,:]
    coeff = Q.conj().T @ A @ Q
    def integrate(z):
        return Q @ (coeff * np.exp(1j*z*w - w*w/4)) @ Q.conj().T
    F = rho @ integrate(c) - integrate(c + sign*1j*beta) @ rho
    return np.array([np.trace(F @ B) for B in probes])
c = .58
assert_small(tests(H,A,c))
assert np.max(abs(tests(H,A,c,-1))) > .01
print('Gaussian KMS identity and reversed-shift negative control passed')
step = 1e-5
diff = (tests((1+step)*H,A,c)-tests((1-step)*H,A,c))/(2*step)
# Integrate at the shifted center instead of a single time.
def filt(K,A,c):
    e,Q = np.linalg.eigh(K)
    w = e[:,None]-e[None,:]
    return Q @ ((Q.conj().T @ A @ Q)*np.exp(1j*c*w-w*w/4)) @ Q.conj().T
mat = filt(H,1j*comm(H,A),c+1j*beta)
expected = -1j*beta*np.array([np.trace(rho @ B @ mat) for B in probes])
assert_small(diff-expected,2e-8)
assert np.max(abs(diff)) > .01
assert_small([np.trace(rho @ comm(H,B)) for B in probes])
assert max(abs(np.trace(rho @ comm(paulis[0],B))) for B in probes) > .01
print('Commuting tangent identity, stationarity blind direction and noncommuting direction passed')

# Compare normalized derivatives through order 8 by repeated commutators.
# In exponential generating coefficients, the Volterra integral of
# (t-u)^p/p! times u^q/q! contributes one at order p+q+1.
def ad(G,k,M):
    for _ in range(k):
        M = 1j*comm(G,M)
    return M
zero = np.zeros_like(A)
def stopped(idx, J, dep, order):
    T = sum((terms[l] for l in J),zero)
    if dep == 0:
        return comm(paulis[idx],ad(T,order,A))
    assert_small(comm(paulis[idx],A))
    disj = sum((terms[l] for l in J if support[l].isdisjoint(support[idx])),zero)
    out = zero.copy()
    for q in range(order):
        inner = sum((1j*coef[l]*comm(paulis[idx],stopped(l,J,dep-1,q))
                     for l in J if not support[l].isdisjoint(support[idx])),zero)
        out += ad(disj,order-1-q,inner)
    return out
prev = []
tested = 0
for r,shell in enumerate([[0,3],[1,4],[2]]):
    old = sum((terms[i] for i in prev),zero)
    new = old + sum(terms[i] for i in shell)
    alive = False
    for l in range(9):
        direct = ad(new,l,A)-ad(old,l,A)
        if l < r+1:
            assert_small(direct)
        out = zero.copy()
        for q in range(l):
            inner = sum(1j*coef[i]*stopped(i,prev,r,q) for i in shell)
            out += ad(new,l-1-q,inner)
        assert_small(direct-out,5e-9)
        tested += 1
        alive |= bool(np.max(abs(direct))>.01)
    assert alive
    prev.extend(shell)
print(tested,'nontrivial-shell coefficient comparisons passed, including the zero orders')
# Independent quadrature at positive and negative real times.
nodes,weights = np.polynomial.legendre.leggauss(48)
for t in (-1.4, .0, .91):
    prev = []
    for r,shell in enumerate([[0,3],[1,4],[2]]):
        old = sum((terms[i] for i in prev),zero)
        new = old + sum(terms[i] for i in shell)
        calc = zero.copy()
        for a,b in zip(nodes,weights):
            v = t*(a+1.)/2.
            calc += t*b/2.*alpha(new,1j*comm(new-old,alpha(old,A,v)),t-v)
        assert_small(calc-(alpha(new,A,t)-alpha(old,A,t)))
        prev.extend(shell)
print('Duhamel quadrature for three signed times and three shells passed')
# Conjugating the state by the V-flow would fail without stationarity.
assert np.linalg.norm(comm(rho,paulis[0]))>.01
print('Negative control against arbitrary-state invariance passed')
