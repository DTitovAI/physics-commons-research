"""Small dense tests. Run with python3 -B check.py and NumPy."""
from itertools import product
from functools import reduce
import numpy as np

I,X,Y,Z = (np.eye(2,dtype=complex),np.array([[0,1],[1,0]],complex),
           np.array([[0,-1j],[1j,0]]),np.diag([1.,-1.]))
pauli = [I,X,Y,Z]
def kron(*a):
    return reduce(np.kron,a)
def spec(A,z):
    e,v = np.linalg.eigh(A)
    return (v*np.exp(z*e)) @ v.conj().T
def traceout(a,n,keep):
    rem = [j for j in range(n) if j not in keep]
    p = list(keep)+rem
    t = a.reshape([2]*(2*n)).transpose(p+[n+j for j in p])
    m = 2**len(keep)
    return t.reshape(m,-1,m,2**len(rem)).trace(axis1=1,axis2=3)
def norm2(a,r):
    return np.trace(r @ a.conj().T @ a).real
def entropy(a):
    e = np.linalg.eigvalsh(a)
    assert e[0] > -1e-11
    e = e[e>1e-13]
    return -np.dot(e,np.log(e))
def swap_order(n,sites):
    ix = list(range(2*n))
    for j in sites:
        ix[j],ix[n+j] = ix[n+j],ix[j]
    return np.eye(4**n).reshape([2]*(4*n)).transpose(ix+list(range(2*n,4*n))).reshape(4**n,4**n)
def one(p,j,n):
    return kron(*(p if k==j else I for k in range(n)))
def thermal():
    h = .37*kron(X,I,I)-.4*kron(I,Z,I)+.6*kron(I,I,Y)
    H = h+.93*kron(Y,Z,I)+.5*kron(I,X,X)+.11*kron(X,Y,I)
    W,V = kron(I,Y,I),kron(I,I,Z)
    S = swap_order(3,[0,2])
    errors = []
    for beta,t in product([.21,1.1,2.4],[.0,.42,1.8]):
        U = spec(H,-1j*t)
        rho = spec(H,-beta)
        z = np.trace(rho).real
        rho /= z
        om = spec(h,-beta)
        om /= np.trace(om)
        b = traceout(om,3,[1])
        sig = sum(one(P,1,3) @ rho @ one(P,1,3) for P in pauli)/4
        st = U @ sig @ U.conj().T
        Ys = []
        for P in pauli:
            A = U @ one(P,1,3) @ U.conj().T
            D = traceout(A @ st,3,[1])
            Ys.append(kron(P.conj(),D)/2)
            if P is not I:
                # Check weighted adjoints, exact block projection and (9).
                lap = np.zeros_like(A)
                m = 0.
                for v in (one(q,k,3) for q,k in product((X,Y,Z),(0,2))):
                    c = v @ A-A @ v
                    m += norm2(c,st)
                    lap += v.conj().T @ c-c @ st @ v.conj().T @ np.linalg.inv(st)
                errors.append(abs(np.trace(st @ A.conj().T @ lap)-m))
                bvar = norm2(lap-m*A,st)
                proj = D @ np.linalg.inv(traceout(st,3,[1]))
                pr = norm2(kron(I,proj,I),st)
                assert np.linalg.svd(D,compute_uv=False).sum()**2 <= pr+1e-9
                if m>1e-12:
                    assert pr <= bvar/(m*m+bvar)+1e-9
            y = A @ st @ np.linalg.inv(om)
            u = kron(y,np.eye(8))
            r = norm2(y,om)-.5*norm2(u @ S-S @ u,kron(om,om))
            errors.append(abs(r-norm2(D @ np.linalg.inv(b),b)))
        # Direct construction of reference and chain state.
        bell = np.outer([1,0,0,1],[1,0,0,1])/2
        a = kron(bell,traceout(rho,3,[0,2])).reshape([2]*8)
        a = a.transpose(0,2,1,3,4,6,5,7).reshape(16,16)
        v = kron(I,U)
        rb = traceout(v @ a @ v.conj().T,4,[0,2])
        errors.append(np.max(abs(rb-sum(Ys))))
        def F(q,time):
            w = spec(H,1j*time) @ W @ spec(H,-1j*time)
            m = np.eye(8)
            for a,o in zip(q,[w,V,w,V]):
                m = m @ (spec(H,-a*beta)/z**a) @ o
            return np.trace(m)
        for q,s in [([.25]*4,.25),([.16,.24,.36,.24],.24),([.3,.25,.3,.15],-.3)]:
            errors.append(abs(F(q,t+1j*beta*s)-F(np.array(q)+[s,-s,s,-s],t)))
    assert max(errors)<5e-9, max(errors)
    print("Thermal swap, Bell expansion, weighted adjoint and contour shift tests:",len(errors),"passed")
def circuit():
    # input, control, T=(2,3), L=(4,5), D=(6,7)
    bits = np.array(list(product([0,1],repeat=8)))
    measures = []
    for A in [True,False]:
        perm = []
        for row in bits:
            v = row.copy()
            l = v[1] if A else 1-v[1]
            S = [2,3]+[4,5]*int(l)+[6,7]*int(v[1])
            v[S] ^= v[0]
            for j in S:
                v[0] ^= v[j]
            perm.append(int(''.join(map(str,v)),2))
        assert len(set(perm))==256
        inv = np.argsort(perm)
        M = [one(P,0,8)[np.ix_(inv,inv)] for P in pauli]
        # Complete Pauli tensor of two input and two local test slots.
        def words(j):
            a = []
            for p in M:
                for q in pauli:
                    v = one(q,j,8)
                    cols = np.abs(v).argmax(axis=0)
                    a.append(p[:,cols]*v[cols,np.arange(256)])
            a = np.stack(a)
            return a.reshape(16,-1) @ a.transpose(0,2,1).reshape(16,-1).T/256
        measures.append(np.stack([words(j) for j in range(8)]))
        out = []
        for keep in ([0,1],[0,1,2,3],list(range(6)),list(range(8))):
            rb = sum(kron(p.conj(),traceout(m,8,keep)) for p,m in zip(pauli,M))/512
            out.append((1+len(keep))-entropy(rb)/np.log(2))
        assert np.allclose(out,[0,int(A),1,2],atol=1e-10),out
        print("Encoder","A" if A else "B","information in bits, successive kept sets:",np.rint(out).astype(int).tolist())
    assert np.max(abs(measures[0]-measures[1]))<1e-10
    print("All",measures[0].size,"ordered one-site Pauli tensor entries matched.")
if __name__=="__main__":
    thermal()
    circuit()
