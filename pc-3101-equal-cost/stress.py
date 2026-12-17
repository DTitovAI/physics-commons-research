"""Terminal weights and entangled-code tests on a small data register.
The exact proof uses an external expander family, not these finite matrices.
"""
import numpy as np
from itertools import product

def single(n,gs):
    m=3
    L=n*m*2
    H=np.zeros((L,L))
    H[:6,:6]=np.kron(np.eye(3)-np.ones((3,3))/3,np.eye(2))
    W=np.eye(L)
    for j in range(n-1):
        b=1/(n**.5 if j==n-2 else 1.)
        for c,G in enumerate(gs):
            U=G if j==0 else np.eye(2)
            i=6*j+2*c
            M=np.zeros((L,2))
            M[i:i+2]=np.eye(2)
            M[i+6:i+8]=-b*U
            H+=M@M.T
            W[i+6:i+8,i+6:i+8]=U@W[i:i+2,i:i+2]
    return H,W
def gap(n):
    G=[np.eye(2),np.array([[0.,1.],[1.,0.]]),np.diag([1.,-1.])]
    h,W=single(n,G)
    L=len(h)
    H=np.kron(h,np.eye(L))+np.kron(np.eye(L),h)
    for i in (1,2):
        for s,t in product(range(2),repeat=2):
            v=np.zeros(L*L)
            v[(L-6+s)*L+L-6+2*i+t]=1
            v[(L-6+2*i+s)*L+L-6+t]=-1
            H+=np.outer(v,v)/2
    weights=np.ones(n)
    weights[-1]=np.sqrt(n)
    clocks=np.kron(weights,np.ones(3))
    clocks/=np.linalg.norm(clocks)
    iso=W@np.kron(clocks[:,None],np.eye(2))
    bell=(iso@iso.T)/np.sqrt(2.)
    assert np.linalg.norm(H@bell.ravel())<1.e-12
    e=np.linalg.eigvalsh(H)
    assert abs(e[0])<1.e-11 and e[1]>1.e-6
    return e[1]*n**2
def main():
    print("n^2 times toy valid-sector coupled gap, n=2,3,4:",*[format(gap(n),'.6f') for n in (2,3,4)])
    for n in (2,3,8,17,100,300):
        B=np.eye(n)[:-1]-np.eye(n)[1:]
        B[-1,-1]=-1/np.sqrt(n)
        P=B.T@B
        u=np.ones(n)
        u[-1]=np.sqrt(n)
        assert np.linalg.norm(P@u)<1.e-12
        assert u[-1]**2/(u@u)>=.5
        pinned=P.copy()
        pinned[0,0]+=1
        assert min(np.linalg.eigvalsh(P)[1],np.linalg.eigvalsh(pinned)[0])>=1/(4*n*n)
    # Literal unguarded backward edge at the head immediately before a tail.
    # 1 is star, 2 is a color, 0 is blank.
    assert (1,2,1,0)[:2]==(1,2)
    z=(2,0)+(1,2,1,0)[2:]
    assert z[1:3]==(0,1)
    print("endpoint and pinning tests: 6 sizes. Unguarded transition reaches 0,*.")
if __name__=="__main__":main()
