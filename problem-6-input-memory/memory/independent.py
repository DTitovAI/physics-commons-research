"""Direct complex matrix checks, independent of the projection and Bell recurrences."""
import numpy as np
from functools import reduce
from proofcheck3 import *
I=np.eye(2);X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);Y=1j*X@Z
def P(i):return reduce(np.kron,([I,X,Z,Y][((i>>j)&1)+2*((i>>(j+3))&1)]for j in (2,1,0)))
M=np.array([P(i)for i in range(64)])
def value(q):return q[0]+np.sqrt(7)*q[1]
def rhos(u):
    y=np.array(list(map(value,u)));return np.tensordot(y/y[0]/8,M,axes=1)
T=(I+(X+Y+Z)/np.sqrt(7))/2
def step(R,p,s):
    # Decode by undoing a controlled-X onto the fresh qubit.
    J=np.eye(8);go=np.kron((J+M[p])/2,I)+np.kron((J-M[p])/2,X)
    A=go@np.kron(R,T)@go.conj().T
    i=(1-s)//2
    D=A[i::2,i::2]
    return D/np.trace(D)
def image(v,axes):
    out=[]
    for i in range(64):
        L=np.eye(8,dtype=complex)*(1j**ys(i))
        for bit,x in enumerate(axes):
            if i>>bit&1:L=L@M[x]
        out.append(np.trace(L@v)/8)
    return np.tensordot(np.array(out),M,axes=1)
def test():
    nodes=[[]]+load('tree')['nodes'];U=[state(p)for p in nodes]
    R=[rhos(u)for u in U]
    assert np.allclose(R[0],np.kron(np.kron(T,T),T),rtol=0,atol=1.e-14)
    for p,q in product(range(64),repeat=2):
        assert np.array_equal(M[p]@M[q],(1j**F[p][q])*M[p^q])
    for i,r in enumerate(R):
        assert np.min(np.linalg.eigvalsh(r))>0
        for p,s in product(range(1,64),(1,-1)):
            d=step(r,p,s)
            assert np.max(abs(d-rhos(advance(U[i],p,s))))<1e-13
            # Postselection and logical observables on the original register.
            proj=(np.eye(8)+s*M[p])/2
            z=proj@r@proj;z=z/np.trace(z)
            g=project(U[i],p,s)
            for (h,j),a in zip(frame(p),g):
                assert abs(j*np.trace(M[h]@z)-value(a)/value(g[0]))<1e-13
    # All Bell pairs in each reported extremal frame using 64-dimensional matrices.
    perm=[(i>>3)|((i&7)<<3)for i in range(64)]
    V=np.column_stack([M[j].reshape(-1)for j in perm])/np.sqrt(8)
    assert np.max(abs(V.conj().T@V-np.eye(64)))<1e-14
    n=0;count=0;seen=set()
    for line in Path('bridge.log').read_text().splitlines():
        x=line.split();a,b=map(int,x[:2]);seen.add((a,b))
        p,j=map(int,x[15:17]);axes=list(map(int,x[-6:]));assert len(axes)==6
        W=image(R[b],axes)
        assert np.max(abs(np.linalg.eigvalsh(W)-np.linalg.eigvalsh(R[b])))<1e-12
        A=V.conj().T@np.kron(R[a],W)@V
        den=np.diag(A).real
        F0=abs(den[:,None]-den)+2*(abs(A.real)+abs(A.imag))
        h=np.sqrt(7)/3*F0/(den[:,None]+den);np.fill_diagonal(h,0)
        assert abs(h[p,j]-float(x[13]))<2.e-13 and abs(h.max()-h[p,j])<2.e-13
        assert int(x[5])==2016*int(x[3]) and x[7]==x[9]==x[11]=='0'
        n+=int(x[5]);count+=1
    assert count==21 and seen=={(a,b)for a in range(6)for b in range(a+1)}
    print('Pauli products 4096, input and reduction checks 756 each, independent Bell frames',count,'pairs',count*2016,'main exact tests',n)
if __name__=='__main__':test()
