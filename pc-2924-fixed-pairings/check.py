"""Test target moments and their common eigenspace. NumPy only."""
from itertools import product
from functools import reduce
import numpy as np

I = np.eye(2,dtype=complex)
X = np.array([[0,1],[1,0]],complex)
Z = np.diag([1.,-1.])
Y = 1j*X@Z
P = (I,X,Y,Z)


def tensor(ops):
    return reduce(np.kron,ops)


def single(n,i,p):
    return tensor([p if j==i else I for j in range(n)])


def vector(U):
    return U.T.ravel()/np.sqrt(len(U))


def random_gate(n,rng):
    a = rng.normal(size=(2**n,2**n,2))
    return np.linalg.qr(a[:,:,0]+1j*a[:,:,1])[0]


def test(U,label):
    d = len(U)
    n = d.bit_length()-1
    v = vector(U)
    words = list(product(range(4),repeat=n))
    basis = np.array([tensor([P[j] for j in c]) for c in words])
    projector = np.eye(d*d,dtype=complex)
    w = s = count = bad = 0
    for i,p in product(range(n),(X,Z)):
        q = single(n,i,p)
        R = (U.conj().T@q@U).T
        coeff = np.einsum('aij,ji->a',basis,R)/d
        assert max(abs(coeff.imag))<1e-12 and abs(coeff@coeff-1)<1e-12
        measured = np.einsum('a,aij->ij',coeff.real,basis)
        assert np.linalg.norm(measured-R)<1e-11
        a = np.flatnonzero(abs(coeff)>1e-11)
        count += len(a)
        union = {j for k in a for j,t in enumerate(words[k]) if t}
        s = max(s,len(union))
        w = max(w,sum(abs(coeff)))
        S = np.kron(measured,q)
        assert np.linalg.norm(S@v-v)<1e-11
        assert np.linalg.norm(S.conj()@v.conj()-v.conj())<1e-11
        bad = max(bad,np.linalg.norm(np.kron(R.T,q)@v-v))
        projector = (projector+projector@S)/2
    assert w <= 2**s+1e-10
    assert np.linalg.norm(projector-np.outer(v,v.conj()))<1e-10
    if label=='complex':
        assert bad>.1
    if label=='Clifford':
        assert count==2*n and abs(w-1)<1e-10
    print(label,n,'support',s,'max l1 %.6f'%w,'words',count,
          'max mismatch if transpose omitted %.6f'%bad)


def phase(t):
    return np.diag([1,1,1,np.exp(1j*t)])


def main():
    rng = np.random.default_rng(2924)
    for n in (2,3):
        test(random_gate(n,rng),'complex')
    test(np.eye(4)[[0,1,3,2]],'Clifford')
    t,r = .81,1.43
    A,B = phase(t),phase(r)
    R = (A.conj().T@np.kron(X,I)@A).T
    assert np.linalg.norm(R-np.kron(X,(I+Z)/2)-
        np.kron(np.cos(t)*X+np.sin(t)*Y,(I-Z)/2))<1e-12
    U = np.kron(A,B)
    test(U,'two phases')
    v = vector(np.kron(A.conj(),B))
    scores = []
    for target in (U,U.conj()):
        loss = 1-abs(np.vdot(vector(target),v))**2
        moment = 0
        for i in range(4):
            p = single(4,i,X)
            S = np.kron((target.conj().T@p@target).T,p)
            moment += np.linalg.norm(S@v-v)**2/4
        assert .01 < loss <= moment+1e-11
        scores.append(round(float(loss),6))
    print('conjugating just one phase, losses for two common orientations',scores)
    # Explicit unflagged complete replacement on one of the input sizes.
    rho = np.diag([.1,.2,.3,.4])
    v = vector(A)
    assert abs(np.vdot(v,np.kron(np.eye(4)/4,rho)@v)-1/16)<1e-12
    print('rank-one Choi projectors and replacement-branch overlap verified')


if __name__=='__main__':
    main()
