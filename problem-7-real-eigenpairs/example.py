"""Optional floating point reconstruction of the 24 terms. NumPy only."""
import numpy as np
import certify as C
from audit import algebra
from pathlib import Path
import json
def main():
    raw=json.loads(Path(__file__).with_name('center.json').read_text())
    t=np.array([v/C.Q for v in raw])
    R=np.array(C.quat(t[:3],False));L=np.array(C.quat(t[3:6],True))
    A=[];B=[]
    for s,c in [(1,1),(-1,t[6]+1j)]:
        D=(np.eye(4)+1j*R)@(np.eye(4)+s*1j*L)
        for z in np.sqrt(c/1j)*D.T:
            a=np.r_[z.real,z.imag]; b=np.r_[-z.imag,z.real]
            A.extend([a,b]);B.extend([b,a])
    # Find the diagonalizing basis for the three residual matrices.
    S=t[31:].reshape(8,8)
    e,X=np.linalg.eig(S)
    # A complex return dtype can still encode exactly real data.
    if np.any(e.imag != 0) or np.any(X.imag != 0):
        raise ValueError("Expected real eigenvalues and eigenvectors")
    e, X = e.real, X.real
    X=np.linalg.inv(X)
    A.extend(X);B.extend(X)
    T=np.array(algebra())
    G=np.einsum('mi,mj->ijm',np.array(A),np.array(B)).reshape(64,24)
    C0,_,rank,_=np.linalg.lstsq(G,T.reshape(8,64).T,rcond=None)
    err=np.max(abs(G@C0-T.reshape(8,64).T))
    print('products',len(A),'column rank',rank,'maximum absolute error',float(err))
    assert err<1.e-9
    # Output in the task basis. These are numerical samples only.
    def unperm(A,p):
        return np.array(A)[:,np.abs(p)-1]*np.sign(p)
    A=unperm(A,[1,2,3,6,-4,-8,7,5])
    B=unperm(B,[1,-2,-3,6,4,-8,7,5])
    C0=unperm(C0,[1,2,3,5,-4,-7,6,8])
    return list(zip(A,B,C0))
if __name__=='__main__':main()
