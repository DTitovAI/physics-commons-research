"""Independent small matrix replay of the five-party protocols. Requires NumPy."""
import numpy as np
from itertools import product

def run(p,m):
    d=p**m
    omega=np.exp(2j*np.pi/d)
    I=np.eye(d,dtype=complex)
    Z=np.diag(omega**np.arange(d))
    X=np.roll(I,1,axis=0)
    def sq(A):
        l,U=np.linalg.eigh(A)
        assert l.min()>.49
        return (U*np.sqrt(l))@U.conj().T
    def state():
        j=np.indices((d,)*5)
        f=sum(j[i]*j[(i+1)%5] for i in range(5))
        return omega**(f%d)/np.sqrt(d**5)
    def act(psi,A,j):
        if np.array_equal(A,I):return psi
        return np.moveaxis(np.tensordot(A,psi,axes=(1,j)),0,j)
    h=[I.copy() for _ in range(5)]
    for r in range(1,m+1):
        for site,U in [(0 if r%2 else 2,Z),(1,X.conj().T)]:
            B=np.linalg.matrix_power(U,d//p**r)
            h[site]+=(B+B.conj().T)/(4*m)
    psi=state()
    target=psi.copy()
    for i,M in enumerate(h):target=act(target,sq(M),i)
    assert abs(np.linalg.norm(target)-1)<1e-11
    def S(a,b):
        t=[a,0,b,0,0]
        return [np.linalg.matrix_power(X,t[j])@np.linalg.matrix_power(Z,(t[j-1]+t[(j+1)%5])%d) for j in range(5)]
    orbit={}
    for a,b in product(range(d),repeat=2):
        orbit[a,b]=np.array([U.conj().T@H@U for H,U in zip(h,S(a,b))])
    def mean(B):return np.mean([orbit[x] for x in B],axis=0)
    err=[0.,0.,0.,0.]
    def check(i,val):
        err[i]=max(err[i],float(val))
        assert val<3e-10
    def visit(B,step,st):
        D=mean(B)
        if step==0:check(0,np.max(abs(D-I)))
        if step==m+1:
            assert len(B)==1
            for j,V in enumerate(S(*B[0])):st=act(st,V,j)
            check(2,abs(np.linalg.norm(st)**2-1/d**2))
            check(3,np.linalg.norm(d*st-target))
            return
        site=1 if not step else 0 if step%2 else 2
        sub={}
        for a,b in B:
            key=(a+b)%d if not step else a%p**step
            sub.setdefault(key,[]).append((a,b))
        W=np.linalg.inv(sq(D[site]))
        acc=0
        for C in sub.values():
            E=mean(C)
            for j in range(5):
                if j!=site:check(0,np.linalg.norm(D[j]-E[j]))
            M=np.sqrt(len(C)/len(B))*sq(E[site])@W
            acc+=M.conj().T@M
            visit(C,step+1,act(st,M,site))
        check(1,np.linalg.norm(acc-I))
    visit(list(orbit),0,psi)
    print('d',d,'leaves',d*d,'errors (unchanged factors, completeness, probability, target vector)',*(f'{v:.3g}' for v in err))
if __name__=='__main__':
    assert __debug__
    run(3,1)
    run(3,2)
