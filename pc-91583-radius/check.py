"""Finite consistency checks for the analytic proof. Python 3 and NumPy."""
from itertools import combinations_with_replacement
from math import pi, sqrt
import numpy as np

d = sqrt(2)-1
rng = np.random.default_rng(91583)
def near(x, y, tol=2e-9):
    scale = max(1., np.max(np.abs(x)), np.max(np.abs(y)))
    assert np.max(np.abs(x-y)) < tol*scale
def cnormal(shape):
    return rng.standard_normal(shape)+1j*rng.standard_normal(shape)

# Generate the Fock words in the original order, independent of the index formula.
words = 0
for m in range(1, 23):
    J = (m+1)*(m+2)//2
    def word(indices):
        return tuple(indices.count(i) for i in range(m))
    basis = sorted(word(t) for q in range(3)
                   for t in combinations_with_replacement(range(m), q))
    assert len(set(basis)) == J
    words += J
    idx = np.arange(1, m+1)
    theta = pi*idx*(idx-1)/(2*J)
    phase = -pi*idx*(idx+1)/J+theta
    a = np.zeros(m, complex)
    M = np.zeros((m,m), complex)
    for j, n in enumerate(basis):
        v = np.array(n[::-1])
        term = np.exp(1j*(2*pi*j/J+phase@v))
        modes = np.repeat(idx-1, v)
        if len(modes) == 1:
            a[modes[0]] = term
        if len(modes) == 2:
            r,s = modes
            M[r,s] = M[s,r] = term*(sqrt(2) if r==s else 1.)
    near(a, np.exp(1j*theta))
    near(M, d*np.eye(m)+np.exp(1j*abs(theta[:,None]-theta)))
    # Direct real rank on all Hermitian generators after the top degree test.
    cols = []
    for r in range(m):
        for s in range(r,m):
            for z in ([1] if r==s else [1,1j]):
                A = np.zeros_like(M)
                A[r,s], A[s,r] = z, np.conj(z)
                cols.append(np.r_[A@a, (A@M+M@A.T).ravel()])
    T = np.array(cols)
    assert np.linalg.matrix_rank(np.hstack((T.real,T.imag)))==m*m
print(words, 'Fock words, all passive ranks through m=22 OK')

links = 0
for m in [2,3,4,5,7,10,17,32,64,96,128]:
    J = (m+1)*(m+2)//2
    h = np.arange(1,m)*pi/J
    t = np.r_[0.,np.cumsum(h)]
    B = np.exp(1j*abs(t[:,None]-t))
    I = np.eye(m)
    M = d*I+B
    E = np.diag([1]+[0]*(m-2)+[1])
    cot = 1/np.tan(h)
    H = np.diag(np.r_[cot,0]+np.r_[0,cot])/2
    H -= np.diag(.5/np.sin(h),1)+np.diag(.5/np.sin(h),-1)
    near(B@(E/2+1j*H), I)
    near(M.conj().T@M, d*d*I+B.conj().T@(I+d*E)@B)
    for k in [.7/m, 1., 3., J/5.]:
        sigma = sqrt(d*d+1/k**2)
        alpha,beta = 1/(sigma-d),1/(sigma+d)
        w = cnormal(m)
        y = B@w.conj()
        f = sigma*w-M@w.conj()
        X,Y = sqrt(alpha)*y.real, sqrt(beta)*y.imag
        R,S = (X-Y)/sqrt(2),(X+Y)/sqrt(2)
        F = k*(sqrt(alpha)*f.real-sqrt(beta)*f.imag)/sqrt(2)
        G = -k*(sqrt(alpha)*f.real+sqrt(beta)*f.imag)/sqrt(2)
        for Z,b,q,g in [(R,k*(d*R-sigma*S),k,F),(S,k*(sigma*R-d*S),-k,G)]:
            near(H@Z, q*Z+E@b/2+g, 2e-7)
            vp = np.r_[(Z[1:]-np.cos(h)*Z[:-1])/np.sin(h), b[-1]]
            vm = np.r_[-b[0], (np.cos(h)*Z[1:]-Z[:-1])/np.sin(h)]
            near(vm-vp, 2*(q*Z+g), 2e-7)
            g0 = 1+2*q*cot-q*q
            near((vp[:-1]+q*Z[:-1])**2+g0*Z[:-1]**2,
                 (vm[1:]-q*Z[1:])**2+g0*Z[1:]**2)
            links += m-1
    if m<5:
        continue
    # Real eigenvectors give a unitary Takagi basis.
    sig,V = np.linalg.eigh(np.block([[M.real,M.imag],[M.imag,-M.real]]))
    V = V[:m,m:]+1j*V[m:,m:]
    sig = sig[m:]
    near(V.conj().T@V,I)
    near(M@V.conj(), V*sig)
    assert sig[0]>d
    an = V.conj().T@B[:,0]
    D = np.diag(sig)
    changed = D.copy()
    changed[:4,:4] = d*I[:4,:4]
    _,_,vv = np.linalg.svd(np.array([an.real[:4],an.imag[:4]]),full_matrices=True)
    x,y = vv[2:]
    A = np.zeros_like(M)
    A[:4,:4] = 1j*(np.outer(x,y)-np.outer(y,x))
    assert np.linalg.norm(A)>1
    near(A@an, np.zeros(m))
    near(A@changed+changed@A.T, np.zeros_like(M))
    if m in (5,10,32,64,128):
        print('m',m,'constructed error times J^(5/2): %.2f' %
              (np.linalg.norm(changed-D)*J**2/sqrt(2)))
print(links, 'forced link checks, endpoint signs and constructed symmetries OK')
