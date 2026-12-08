"""Reproduce the three-setting test and a two-bin tomography experiment.
The rational tests are exact. The finite Fock-space simulations are numerical.
Run with Python 3.10+ and NumPy, with assertions enabled.
"""
import math
from fractions import Fraction as F
from itertools import product
import numpy as np

weights = [F(1, 4), F(1, 2), F(1, 4)]
signs = [1, -1, 1]
radii = [1, 2, 3]
def moment(p, signed, tilted):
    return sum(w * r**p * (sign if signed else 1)
               * (F(1, 2)**(r*r) if tilted else 1)
               for w, sign, r in zip(weights, signs, radii))
assert moment(0, True, False) == moment(1, True, False) == 0
A, B, C = moment(0,False,True), moment(2,False,True), moment(1,True,True)
assert (2048*A, 2048*B, 2048*C) == (321,521,131)
assert F(2,3)*B > A and C > 0
print("Exact moments: both first phase and mean field vanish.")
print("2048 times A, B, C:", *(int(2048*t) for t in (A,B,C)))
noisy = [(float(w), r*sgn) for w,r,sgn in zip(weights,radii,signs)]
blind = [(float(w)*.5, s*r) for w,r in zip(weights,radii) for s in (1,-1)]

def occupation(K,N):
    return sorted((m for m in product(range(N+1),repeat=K) if sum(m)<=N),
                  key=lambda m:(sum(m),m))
def losses(basis, eta):
    # Independent vacuum beam splitters, resolved by the number lost per bin.
    idx = {m:i for i,m in enumerate(basis)}
    ops = []
    for l in basis:
        L = np.zeros((len(basis),len(basis)))
        for j,m in enumerate(basis):
            if any(i>n for i,n in zip(l,m)):
                continue
            dest = tuple(n-i for i,n in zip(l,m))
            L[idx[dest],j] = math.sqrt(math.prod(
                math.comb(n,i)*e**(n-i)*(1-e)**i for n,i,e in zip(m,l,eta)))
        ops.append(L)
    assert np.allclose(sum(L.T @ L for L in ops), np.eye(len(basis)))
    return ops

def coh(z,basis):
    return np.exp(-.5*np.vdot(z,z).real)*np.array([
        math.prod(v**i/math.sqrt(math.factorial(i)) for v,i in zip(z,m))
        for m in basis])
def kernel(z,basis,ops,law,kappa):
    M = np.zeros((len(basis),len(basis)),complex)
    for w,c in law:
        v = coh(c*z,basis)
        M += kappa*w*np.outer(v,v.conj())
    return sum(L.T @ M @ L for L in ops)

def direct(rho,z,basis,eta,law,kappa):
    # Independent normally ordered input effect. Each mode contributes
    # exp(-|v|^2) sum_l sqrt(m!n!)/(l!(m-l)!(n-l)!) times loss and powers.
    total = 0j
    for w,c in law:
        v = c*z
        val = 0j
        for i,m in enumerate(basis):
            for j,n in enumerate(basis):
                entry = 1.
                for a,b,h,e in zip(m,n,v,eta):
                    h = h*math.sqrt(e)
                    entry *= sum(
                        math.sqrt(math.factorial(a)*math.factorial(b)) *
                        h.conjugate()**(a-u)*h**(b-u)*(1-e)**u /
                        (math.factorial(u)*math.factorial(a-u)*math.factorial(b-u))
                        for u in range(1+min(a,b)))
                val += rho[i,j]*entry
        total += kappa*w*np.exp(-np.vdot(v,v).real)*val
    assert abs(total.imag)<2e-13
    return total.real

x = math.log(2)
phase = np.exp(2j*np.pi*np.arange(3)/3)
b = occupation(1,1)
rho = np.array([[.94,.14-.11j],[.14+.11j,.06]])
assert min(np.linalg.eigvalsh(rho))>0
for e in (.03,.25,1.):
    eta = [e]
    ops = losses(b,eta)
    p = np.array([np.trace(rho @ kernel(np.array([math.sqrt(x)*s]),
                                        b,ops,noisy,.97)).real for s in phase])
    diag = (p.mean()/.97-float(A))/(e*(x*float(B)-float(A)))
    off = np.mean(p*phase.conj())/(.97*math.sqrt(e*x)*float(C))
    assert abs(diag-rho[1,1])<2e-13 and abs(off-rho[0,1])<2e-13
    print("Qubit eta %.2f, no-click probabilities"%e,*(f"{v:.7f}" for v in p))

def traceless(D):
    mats = []
    for i in range(1,D):
        q = np.zeros(D)
        q[:i],q[i] = 1,-i
        mats.append(np.diag(q)/np.linalg.norm(q))
        for j in range(i):
            for v in (1,1j):
                m = np.zeros((D,D),complex)
                m[i,j],m[j,i] = v,np.conj(v)
                mats.append(m/math.sqrt(2))
    H = np.array(mats)
    assert np.allclose(np.einsum('aij,bji->ab',H,H),np.eye(D*D-1))
    return H
def greedy(rows):
    rest = rows.copy()
    indices = []
    for _ in range(rows.shape[1]):
        norms = np.linalg.norm(rest,axis=1)
        i = int(np.argmax(norms))
        assert norms[i]>1e-7
        indices.append(i)
        y = rest[i]/norms[i]
        rest -= np.outer(rest @ y,y)
    return indices
def numerical_rank(s):
    return int(sum(s>1e-10))
def experiment():
    basis = occupation(2,2)
    D = len(basis)
    H = traceless(D)
    kappa = .98
    rng = np.random.default_rng(5656)
    settings = np.sqrt(rng.uniform(.005,1.4,(450,2)))*np.exp(
        2j*np.pi*rng.random((450,2)))
    G = rng.normal(size=(D,D))+1j*rng.normal(size=(D,D))
    rho = G @ G.conj().T
    rho /= np.trace(rho)
    rho *= .12
    rho[0,0] += .88
    def design(settings,eta,law):
        ops = losses(basis,eta)
        arr = np.array([kernel(z,basis,ops,law,kappa) for z in settings])
        eigs = np.linalg.eigvalsh(arr)
        assert eigs.min()>-1e-13 and eigs.max()<=1+1e-13
        return np.einsum('rij,aji->ra',arr,H).real, np.trace(arr,axis1=1,axis2=2).real/D
    eta = (.8,.6)
    S = settings[greedy(design(settings,eta,noisy)[0])]
    R,offset = design(S,eta,noisy)
    assert R.shape == (35,35)
    singular = np.linalg.svd(R,compute_uv=False)
    assert singular[-1]>.00001
    p = np.array([direct(rho,z,basis,eta,noisy,kappa) for z in S])
    def reconstruct(q):
        return np.eye(D)/D+np.einsum('a,aij->ij',np.linalg.solve(R,q-offset),H)
    err = np.linalg.norm(reconstruct(p)-rho)
    assert err<1e-11
    print("Two bins, total N <= 2, 35 settings, rank",numerical_rank(singular),
          "smallest singular value %.7g"%singular[-1])
    print("Direct probability inversion, Frobenius error < 1e-11")
    # Same marginal amplitude and phase laws, now independent. R flips by
    # a COMMON sign on the two bins, leaving only equal total parity sectors.
    for label,eff,law,want in [("independent sign",eta,blind,19),
                               ("second mode erased",(.8,0.),noisy,8),
                               ("smaller eta",(.4,.3),noisy,35)]:
        s = np.linalg.svd(design(S,eff,law)[0],compute_uv=False)
        assert numerical_rank(s)==want
        print(label,"rank",want,"last retained singular value %.7g"%s[want-1])
    shots = 10**7
    q = rng.binomial(shots,p)/shots
    est = reconstruct(q)
    delta = np.max(abs(p-q))
    empirical = np.linalg.norm(est-rho)
    assert empirical <= np.sqrt(len(p))*delta/singular[-1]+1e-10
    print("Simulated linear inversion at %d shots per setting, Frobenius error %.6f"%
          (shots,empirical))
experiment()
print("PASS")
