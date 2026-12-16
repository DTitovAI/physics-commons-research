"""Check all joint calibration records through four sites and tilted moments."""
import numpy as np
from itertools import product
from check import I, X, Y, Z, tensor, vector, random_gate, single


def joint(n):
    d = 2**n
    tests = []
    for j in range(1,n):
        for p in (1,2,3):
            base = [X if p!=3 else I for i in range(n)]
            base[0] = base[j] = [I,X,Y,Z][p]
            def change(h,q):
                b = base.copy()
                b[h] = [I,X,Y,Z][q]
                return tensor(b)
            main = tensor(base)
            cross = [change(h,q) for h in [0,j] for q in (1,2,3) if p!=q]
            tests.append((j,p,main,cross))
    signs = list(product((1,-1),repeat=n))
    count = 0
    for bx,bz in product(signs,repeat=2):
        frame = tensor([(Z if x<0 else I)@(X if z<0 else I) for x,z in zip(bx,bz)])
        for h in signs:
            k = sum((h[i]<0)<<(n-i-1) for i in range(1,n))
            v = (frame[:,k]+h[0]*frame[:,d-1-k])/np.sqrt(2)
            count += 1
            for j,p,main,cross in tests:
                x,z = h[0]*np.prod(bx), h[j]*bz[0]*bz[j]
                sign = [None,x,-x*z,z][p]
                assert np.linalg.norm(main@v-sign*v)<1e-12
                assert all(abs(np.vdot(v,Q@v))<1e-12 for Q in cross)
                if p==2:
                    assert np.linalg.norm(-main@v-sign*v)>1.99
    print(n,'qubits, GHZ records',count,'words per record',len(tests)*5)


def teleport(U):
    n = 2
    phi = vector(I).reshape(2,2)
    # Explicit AC input, D-B Bell sources and C-D Bell projections.
    state = np.einsum('ac,db,ef->acdebf',vector(U).reshape(4,4),phi,phi)
    state = state.reshape(4,2,2,2,2,4)
    tilts = [(X+Z)/np.sqrt(2),(X-Z)/np.sqrt(2)]
    for tup in product((1,-1),repeat=4):
        bx,bz = tup[:2],tup[2:]
        bells = [((Z if a<0 else I)@(X if b<0 else I)@phi) for a,b in zip(bx,bz)]
        v = np.einsum('aijklm,ik,jl->am',state,*bells).ravel()
        assert abs(np.linalg.norm(v)-.25)<1e-12
        v *= 4
        for i,p in product(range(n),(0,1)):
            R = (U.conj().T@single(n,i,(X,Z)[p])@U).T
            terms = [np.vdot(v,np.kron(R,single(n,i,T))@v) for T in tilts]
            score = (bx,bz)[p][i]*(terms[0]+(-1)**p*terms[1])/np.sqrt(2)
            assert abs(score-1)<1e-12
    print('all Bell frames and recombined tilted scores verified')


if __name__=='__main__':
    for n in (2,3,4):
        joint(n)
    teleport(np.eye(4))
    teleport(random_gate(2,np.random.default_rng(6842)))
