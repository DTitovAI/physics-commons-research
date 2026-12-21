"""Finite illustrations of the contacts and operator step. Requires NumPy."""
import itertools
import numpy as np

def contacts():
    total = 0
    for n in (16, 20, 32):
        for j, offset, left, right in itertools.product(range(n), (-1, 0), (0, 1), (0, 1)):
            ids = ([j-1] if left else []) + [j+offset, j+offset+1] + ([j+1] if right else [])
            label = lambda i: 'ABCB'[(i % n) // (n // 4)]
            x = label(j)
            neighbors = ''.join(map(label,ids))
            assert j in ids
            if x == 'B':
                assert 'A' not in neighbors or 'C' not in neighbors
                assert 'B' in neighbors
                assert neighbors.strip('AC') == 'B'*neighbors.count('B')
            else:
                assert ('C' if x=='A' else 'A') not in neighbors
            total += 1
        print(n, 'sectors: all interface patterns pass')
    print('patterns checked',total)

def logp(m):
    s, u = np.linalg.eigh(m)
    assert s.min() > -1e-10
    f = np.zeros_like(s)
    f[s>1e-11] = np.log(s[s>1e-11])
    return (u*f)@u.conj().T

def lifted(m, keep, dims):
    n=len(dims)
    drop=tuple(i for i in range(n) if i not in keep)
    a=int(np.prod([dims[i] for i in keep]))
    b=len(m)//a
    perm=keep+drop
    p=perm+tuple(i+n for i in perm)
    mat=m.reshape(dims*2).transpose(p).reshape(a,b,a,b).trace(axis1=1,axis2=3)
    d=tuple(dims[i] for i in perm)
    lift=np.kron(logp(mat),np.eye(b))
    return lift.reshape(d*2).transpose(np.argsort(p)).reshape(m.shape)

def diagnostics(rho,tau):
    dims=(2,len(rho)//4,2)
    K=logp(rho)
    for part,sg in (((0,1),-1),((1,2),-1),((1,),1)):
        lift=lifted(rho,part,dims)
        assert np.linalg.norm(lift-lifted(tau,part,dims)) < 1e-9
        K+=sg*lift
    F=np.trace(K@rho).real
    centered=K-F*np.eye(len(K))
    var=np.trace(centered@centered@rho).real
    s,v=np.linalg.eigh(rho)
    P=v[:,s>1e-10]@v[:,s>1e-10].conj().T
    gap=np.linalg.norm(tau@P-np.exp(-F)*rho)
    print('rank',round(np.trace(P).real),'F %.9f   variance %.3g   projection residual %.3g'%(F,abs(var),gap))
    return F,var,gap

def state_tests():
    tau=np.eye(8)/8
    signs=np.array([(-1)**sum(x) for x in itertools.product((0,1),repeat=3)])
    F,var,gap=diagnostics(np.diag(1+signs)/8,tau)
    assert abs(F-np.log(2))+abs(var)+gap < 1e-10
    F,var,gap=diagnostics(np.diag(1+.65*signs)/8,tau)
    assert var>.01 and gap>.01
    # Two orthogonal flags, maximally entangled AC conditional on each.
    # Change B basis. Only the algebra is tested, not lattice extendibility.
    rho=np.zeros((8,8),complex)
    for j,p in enumerate((.7,.3)):
        v=np.zeros(8,complex)
        v[[2*j,2*j+5]]=[1,1j**j]
        rho+=p*np.outer(v,v.conj())/2
    tau=np.kron(np.kron(np.eye(2)/2,np.diag([.7,.3])),np.eye(2)/2)
    U=np.kron(np.kron(np.eye(2), np.array([[1,1j],[1j,1]])/np.sqrt(2)),np.eye(2))
    F,var,gap=diagnostics(U@rho@U.conj().T,U@tau@U.conj().T)
    assert abs(F-np.log(4))+abs(var)+gap < 1e-9
    F,var,gap=diagnostics(tau,tau)
    assert abs(F)+abs(var)+gap<1e-10

if __name__=='__main__':
    contacts()
    state_tests()

def actual_rings(n):
    """Entropy in bits of actual edge-offset data, by exact GF(2) row reduction."""
    edges=set()
    for k in range(3):
        for j in range(n):
            x=k*n+j
            edges.add(tuple(sorted((x,k*n+(j+1)%n))))
            if k:
                for shift in ((0,1) if k==1 else (-1,0)):
                    edges.add(((k-1)*n+(j+shift)%n,x))
    rows={x:[] for x in range(3*n)}
    for e,(x,y) in enumerate(sorted(edges),3*n):
        for v in (x,y):
            rows[v].append((1<<v)|(1<<e))

    def S(R):
        pivots={}
        for x in R:
            for u in rows[x]:
                while u:
                    k=u.bit_length()
                    if k not in pivots:
                        pivots[k]=u
                        break
                    u^=pivots[k]
        return len(pivots)

    def F(R):
        A={x for x in R if x%n<n//4}
        C={x for x in R if n//2<=x%n<3*n//4}
        B=R-A-C
        return S(A|B)+S(C|B)-S(B)-S(R)

    X,Y=set(range(n)),set(range(2*n,3*n))
    assert S(X)+S(Y)==S(X|Y)
    count=0
    for start,d,initial in ((0,1,X),(2,-1,Y)):
        for order in (range(n),range(n-1,-1,-1),sorted(range(n),key=lambda j:(j%2,j))):
            R=initial.copy()
            assert F(R)==1
            for k in (1,start+2*d):
                for j in order:
                    R.add(k*n+j)
                    assert F(R)==1
                    count+=1
    print(n,'sectors: rank-based deformations',count,'all F=1 bit')

if __name__=='__main__':
    actual_rings(16)
    actual_rings(20)
