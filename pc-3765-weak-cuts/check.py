"""Deterministic matrix checks for the endpoint argument. Requires NumPy."""
import numpy as np
from functools import reduce
rng=np.random.default_rng(3765)
I=np.eye(2)
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def fields(n):
    return [[reduce(np.kron,[x if i==k else I for k in range(n)]) for x in P]
            for i in range(n)]
def expect(o,a):
    return (o.conj()@a@o).real
def test(n):
    X=fields(n)
    H=-sum(x[2] for x in X)
    edges=[]
    for i in range(n):
        for j in range(i+1,n):
            c=rng.normal(size=(3,3))
            c*=0.24/(np.linalg.norm(c)*(j-i)*sum(1/r for r in range(1,n)))
            h=sum(c[a,b]*(X[i][a]@X[j][b]) for a,b in np.ndindex(3,3))
            H+=h
            edges.append((i,j,h))
    e,U=np.linalg.eigh(H)
    gap=e[1]-e[0]
    o=U[:,0]
    H-=e[0]*np.eye(len(e))
    last=1.
    assert gap>0.4
    for k in range(1,n):
        l,s,r=np.linalg.svd(o.reshape(2**k,-1),full_matrices=False)
        p=s*s
        assert p[0]>=last/2-1e-11
        last=p[0]
        V=sum(h for i,j,h in edges if i<k<=j)
        a=np.kron(l[:,0],r[0])
        eta=o-s[0]*a
        assert abs(s[0]*expect(a,H)+(a.conj()@V@eta).real)<1e-10
        assert gap*s[0]*np.sqrt(1-p[0])<=np.linalg.norm(V@a)+1e-10
        info=-np.log(p)
        w=((l*(s*info))@r).ravel()
        v=p@(info**2)-(p@info)**2
        assert expect(w,H)>=gap*v-1e-10
        basis=np.array([np.kron(x,y) for x,y in zip(l.T,r)])
        table=(basis.conj()@V@basis.T)*np.outer(s,s)
        assert abs(2*expect(w,H)+np.sum(table*(info[:,None]-info)**2))<1e-9
        for t in (0.1,0.9,1.9):
            state=(l*(s*np.exp(1j*t*info)))@r
            assert abs(expect(state.ravel(),H)-expect(state.ravel(),V)+expect(o,V))<1e-9
            # The conditional relative entropy squared averages to at most M_2.
            weights=np.sum(abs(state)**2,axis=0)
            moment=(abs(l.conj().T@state)**2).T@info
            assert sum(moment**2/weights)<=p@(info**2)+1e-10
for n in (3,4,5,6,7):
    test(n)
print("20 cuts on 3-7 spins: leading vector, prefix step and curvature pass")
print("60 phase tests: marginal energy and conditional information pass")
