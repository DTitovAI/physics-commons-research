"""Full five-qubit consistency test, using complex matrices (diagnostic)."""
import numpy as np
from functools import reduce
from step import *
I=np.eye(2);X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);Y=1j*X @ Z
def P(i):
    return reduce(np.kron,([I,X,Z,Y][((i>>j)&1)+2*((i>>(j+3))&1)] for j in (2,1,0)))
M=np.array([P(i)for i in range(64)])
def val(x):
    return x[0]+np.sqrt(7)*x[1]
def paulis(u):
    return np.array(list(map(val,u)))/val(u[0])
def run():
    T=(I+(X+Y+Z)/np.sqrt(7))/2
    rho=np.array([np.kron(np.tensordot(paulis(u),M,axes=1)/8,np.kron(T,T)) for u in states])
    assert np.linalg.eigvalsh(rho).min()>0
    J=np.eye(32)
    k=0;err=0.
    for p,q in planes():
        A=np.kron(M[p],np.kron(X,X))
        for r,(first,second) in enumerate([(Z,Z),(Z,Y),(Y,Y)]):
            B=np.kron(M[q],np.kron(second,first))
            assert np.array_equal(A @ B,B @ A)
            L=np.array([np.kron(U,np.kron(X if np.any(U @ M[q]!=M[q] @ U) else I,
                                            first if np.any(U @ M[p]!=M[p] @ U) else I)) for U in M])
            assert np.array_equal(L @ A,A @ L) and np.array_equal(L @ B,B @ L)
            for s,t in product((1,-1),repeat=2):
                H=((J+s*A) @ (J+t*B))/4
                assert np.trace(H)==8 and np.array_equal(H @ H,H)
                R=H @ rho @ H
                D=R.transpose((0,2,1)).reshape(7,-1) @ L.reshape(64,-1).T
                assert min(D[:,0].real)>1e-6
                ref=np.array([paulis(case((n,p,q,r,s,t)))for n in range(7)])
                err=max(err,np.max(abs(D/D[:,:1]-ref)))
                k+=7
    assert err<1e-11 and k==26460
    print('direct five-qubit projections',k,'largest Pauli discrepancy < 1e-11')
if __name__=='__main__':run()
