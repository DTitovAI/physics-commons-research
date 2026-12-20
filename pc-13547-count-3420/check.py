# First diagnostics adapted from my PC-13546 check.py (see review.md).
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

# New tests for unknown incidence and for sharing a copy among distant sites.
def slots(n):
    roots=tuple(frozenset(e) for e in itertools.combinations(range(n),2))
    choices=[frozenset(e for j,e in enumerate(roots) if (bits>>j)&1)
             for bits in range(2**len(roots))]
    return roots,[G for G in choices if all(sum(i in e for e in G)<=2 for i in range(n))]

def star(G,S):
    return frozenset(e for e in G if e & S)
def vertices(G):
    return frozenset().union(*G)
roots,graphs=slots(4)
count=miss=0
for true,proposal in itertools.product(graphs,repeat=2):
    for mark in roots:
        # Changed stars outside the queried set are possible.
        Q=naive=reach=mark
        for t in range(2):
            naive |= vertices(star(proposal,naive))
            Q |= vertices(star(true,Q))|vertices(star(proposal,Q))
            reach |= vertices(star(true|proposal,reach))
            assert reach<=Q
            miss+=int(not reach<=naive)
            # Old support only needs a common subset for these fixed proposals.
            old=proposal & true
            trial=star(proposal,Q)|old
            assert star(trial,Q)==star(proposal,Q)
            R=mark
            for _ in range(t+1):
                R|=vertices(star(trial|true,R))
            assert R<=Q
            count+=1
assert miss>0
print(count,"union-ball checks passed,",miss,"misses without discretionary queries")

# An alternating sequence of disjoint matchings.
h=frozenset(frozenset([j,j+1]) for j in range(0,12,2))
k=frozenset(frozenset([j,j+1]) for j in range(1,12,2))
Q=frozenset([0])
for i in range(12):
    Q |= vertices(star(h,Q))|vertices(star(k,Q))
    assert Q==set(range(i+2))
print("Alternating neighbors across 12 rounds passed")

# The two-site measurement, including the actual control-outcome law.
U1=np.exp(.37j)*(np.cos(.51)*I+1j*np.sin(.51)*X)
U2=np.exp(.22j)*(np.cos(.71)*I+1j*np.sin(.71)*X)
psi=np.array([1,0,0,1],complex)/np.sqrt(2)
def expectation(M):
    return psi.conj() @ M @ psi
want=expectation(np.kron(U1,U2))
false=expectation(np.kron(U1,I))*expectation(np.kron(I,U2))
assert abs(false-want)>.1 and abs(want.imag)>.1
# Each Kraus factor includes preparation and control readout.
observed=0j
for u,v in itertools.product([1,1j],repeat=2):
    total=0.
    for x,y in itertools.product([1,-1],repeat=2):
        E=np.kron((I+x*u.conjugate()*U1)/2,(I+y*v.conjugate()*U2)/2)
        pr=expectation(E.conj().T @ E).real
        total+=pr
        observed+=.25*pr*(2*u*x)*(2*v*y)
    assert_small(total-1.)
assert_small(observed-want)

# Regions 0 and 1 are disjoint. They share one competitor, vertex 2.
from fractions import Fraction as Q
edges=[(0,2),(1,2),(1,3),(0,4),(2,5)]
a=Q(1,8)
J={0,1}
prob=Q(0)
for mask in itertools.product([0,1],repeat=6):
    chosen={j for j,v in enumerate(mask) if v}
    conflict=set().union(*(set(edge) for edge in edges if set(edge)<=chosen))
    if J<=chosen-conflict:
        prob+=a**sum(mask)*(1-a)**(6-sum(mask))
assert prob==a**2*(1-a)**3 and prob!=a**2*(1-a)**4
print("Bell-state complex moments and overlapping exclusions passed. Joint probability",prob)

# Disclosed edge between two disconnected baseline sites, including very small scales.
G=.3*kron(Z,I,I)+.7*kron(I,I,X)
edge=kron(X,I,Y)
P=kron(Z,I,I)
for eta in [1.,.25,2**-10,2**-20]:
    K=G+eta*edge
    # Exact Gaussian operator difference equals its restricted Pauli reconstruction.
    delta=filt(K,P,c)-filt(G,P,c)
    local=[kron(x,I,z) for x,z in itertools.product([I,X,Y,Z],repeat=2)]
    co=[np.trace(x @ delta)/(8*eta) for x in local]
    assert_small(delta/eta-sum(x*v for x,v in zip(local,co)),1e-8)
    assert .01<max(abs(x) for x in co)<3
print("A new edge outside both baseline components passed at four scales")
