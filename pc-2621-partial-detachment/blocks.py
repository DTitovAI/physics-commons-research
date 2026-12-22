"""Test a two-orbital recurrence with noncommuting hoppings and end matrices."""
import numpy as np
from scipy.linalg import block_diag
from itertools import combinations

def exterior(A):
    return np.array([[A[i,k]*A[j,l]-A[i,l]*A[j,k]
                      for k,l in combinations(range(A.shape[1]),2)]
                     for i,j in combinations(range(A.shape[0]),2)])
def test():
    I=np.eye(2)
    A=np.array([[1,.18j],[.02,.8]])
    D=np.array([[.74,.1],[.06j,1.1]])
    B=np.array([[.07j,.2],[-.1,0]])
    L=np.array([[4,.13j],[.01,0]])
    R=np.array([[.01,.2],[.12j,.01]])
    assert np.linalg.norm(A@D-D@A)>.01
    for m in [1,2,5,12]:
        S=np.eye(m,k=-1)
        H=np.kron(S.T,A)+np.kron(S,D)+np.kron(np.eye(m),B)
        H[:2,:2]+=D@L
        H[-2:,-2:]+=A@R
        J=np.vstack([I,L])
        K=np.hstack([I,-R])
        for z in [-.65+.4j,1.5+.6j,4.5+1j]:
            T=np.block([[np.linalg.solve(A,z*I-B),-np.linalg.solve(A,D)],
                        [I,np.zeros_like(I)]])
            lhs=np.linalg.det(z*np.eye(m*2)-H)/np.linalg.det(A)**m
            rhs=(exterior(K)@np.linalg.matrix_power(exterior(T),m)@exterior(J))[0,0]
            assert abs(lhs-rhs)<1e-9*max(1,abs(lhs))
        values,V=np.linalg.eig(H)
        j=np.argmax(abs(values))
        U=V[:,j].reshape(m,2)
        v,w=U[0],L@U[0]
        for k in range(m):
            assert np.linalg.norm(v-U[k])<1e-8
            w,v=v,np.linalg.solve(A,values[j]*v-B@v-D@w)
        assert np.linalg.norm(v-R@w)<1e-7
    print('12 noncommuting determinant identities and 4 end-to-end profile tests passed')
if __name__=='__main__':test()
