"""Finite-mode CAR check. No discretization claim for the continuum."""
import numpy as np
from itertools import combinations
from math import sqrt
p=4
rng=np.random.default_rng(1947)

def annih(p):
    out=np.zeros((p,2**p,2**p),complex)
    for i in range(p):
        for t in range(2**p):
            if t&(1<<i):
                out[i,t^(1<<i),t]=(-1)**bin(t% (1<<i)).count("1")
    return out

def randomvec(k):
    v=np.array([complex(*rng.normal(size=2)) if bin(j).count("1")==k else 0j for j in range(2**p)])
    return v/np.linalg.norm(v)
a=annih(p)
P=np.diag([(-1)**bin(t).count("1") for t in range(2**p)])
a1=np.array([np.kron(M,np.eye(2**p)) for M in a])
a2=np.array([np.kron(P,M) for M in a])
K=1/np.sqrt(1+np.subtract.outer(np.arange(p),np.arange(p))**2)
assert np.linalg.eigvalsh(K)[0]>0
def read(v,ops):
    z=ops@v
    g=z@z.conj().T
    n=np.real(g.diagonal())
    pair=sum(K[i,j]*np.linalg.norm(ops[j]@z[i])**2 for i,j in combinations(range(p),2))
    return g,pair-n@K@n/2
def run():
    cases=0
    maxerr=0.
    wrong=0.
    for x,y in [(0,2),(1,1),(1,3),(2,2),(2,3),(3,3),(4,4)]:
        u,v=randomvec(x),randomvec(y)
        g,w=read(u,a)
        h,z=read(v,a)
        exchange=np.real(np.sum(K*g*h.conj()))
        assert exchange>=-1.e-12
        for t in [0.,.05,.21,.5,.72,1.]:
            gamma,actual=read(np.kron(u,v),sqrt(1-t)*a1+sqrt(t)*a2)
            base=(1-t)**2*w+t*t*z
            calc=base-t*(1-t)*exchange
            maxerr=max(maxerr,np.max(abs(gamma-(1-t)*g-t*h)),abs(calc-actual))
            wrong=max(wrong,abs(base+t*(1-t)*exchange-actual))
            cases+=1
    assert maxerr<1.e-11 and wrong>0.2
    print("finite CAR identities:",cases,"max error < 1e-11")
    print("wrong-sign control: max discrepancy %.4f"%wrong)
if __name__=="__main__":
    run()
