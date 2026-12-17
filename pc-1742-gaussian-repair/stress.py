"""Independent algebra and extended sanity checks. Requires NumPy."""
from math import comb, factorial
from fractions import Fraction as F
import numpy as np
if not __debug__: raise RuntimeError('enable assertions')

def exact(d):
    # Weight X and X^2 into new beta laws. Integer tails are binomial cdfs.
    def tail(n,k):
        q=F(18,11*d)
        return sum(comb(n,i)*q**i*(1-q)**(n-i) for i in range(k))
    a=F(11,18)
    return (F(4*d,d+1)*a*tail(d+1,5)-tail(d,4))/(d-1)
def reference(d):
    return F(d,3*(d-1))*3*comb(d-1,3)*sum((-1)**j*comb(3,j)*(F(11*d,18)-1)*(1-F(18,11*d))**(d-3+j)/((d-3+j)*(d-2+j)) for j in range(4))
def check(a,b):
    assert np.max(np.abs(a-b))<3e-12
def test(A):
    d,n=A.shape
    eye=np.eye(d)
    check(A@A.conj().T,eye)
    w=np.sum(abs(A)**2,axis=0)
    p=w/d
    e=A/np.sqrt(w)
    P=np.einsum('ij,kj->jik',e,e.conj())
    overlaps=abs(e.conj().T@e)**2
    check(overlaps@w,np.ones(n))
    for i in range(n):
        # Projected-frame equality without dividing by zero.
        Q=eye-P[i]
        check(np.einsum('a,ajk->jk',w,Q@P@Q),Q)
    if d!=3:return
    sigma=np.zeros_like(P,dtype=complex)
    for i in range(n):
        for j in range(n):
            c=overlaps[i,j]
            if 1-c<1e-12:continue
            U=eye-np.linalg.matrix_power(P[i]-P[j],2)/(1-c)
            check(U@U,U)
            check(U@P[i],np.zeros_like(U))
            sigma[i]+=1.5*p[j]*(1-c)*(eye-U+3*(P[i]+P[j])/8+11*(P[i]-P[j])/16)
        M=7*eye/12+5*P[i]/4
        D=np.einsum('a,ajk->jk',p,P@M@P)
        check(sigma[i],5*M/4-eye/12-np.trace(M)*eye/8+3*D/8)
def main():
    for d in [4,5,6,7,9,27,52,100,256,1024]:
        assert reference(d)==exact(d)
    print('two exact beta evaluations agree, including d=4 and 1024')
    rng=np.random.default_rng(1742)
    for d in [3,4,7,25]:
        for n in (d,d+1,3*d):
            for _ in range(5):
                X=rng.normal(size=(n,d))+1j*rng.normal(size=(n,d))
                A=np.linalg.qr(X)[0].conj().T
                test(A)
                test(np.column_stack((A[:,0]/np.sqrt(2),A[:,0]/np.sqrt(2),A[:,1:])))
    print('120 tight frames, including duplicated columns, pass projected identities')
    print('qutrit normal, tilt and dual identities passed on the d=3 subset')
if __name__=='__main__':main()
