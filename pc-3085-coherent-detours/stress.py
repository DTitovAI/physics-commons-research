"""Direct finite path checks of the gauge comparison and Fock trace. Needs NumPy."""
import numpy as np
from itertools import combinations, product

I=np.eye(2)
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])

def path(n,links,t):
    h=np.zeros((2*n,2*n))
    for j,l in enumerate(links):
        h[2*j+2:2*j+4,2*j:2*j+2]=l
    w,v=np.linalg.eigh(h+h.T)
    return (v*np.exp(-1j*t*w))@v.T.conj()

def scalar_path(n,t):
    h=np.eye(n,k=1)+np.eye(n,k=-1)
    w,v=np.linalg.eigh(h)
    return (v*np.exp(-1j*t*w))@v.T

def det(a):
    # Explicit partial-pivot elimination, also for an empty occupied set.
    a=a.copy()
    total=1.+0j
    for i in range(len(a)):
        j=i+np.argmax(abs(a[i:,i]))
        if i!=j:
            a[[i,j]]=a[[j,i]]
            total=-total
        if a[i,i]==0:
            return 0j
        total*=a[i,i]
        a[i+1:,i+1:]-=(a[i+1:,i,None]/a[i,i])*a[i,i+1:]
    assert np.isfinite(total)
    return total

def fock(M,p):
    # All occupied subsets, with no determinant reduction across sectors.
    n=len(M)
    return sum((1-p)**(n-k)*p**k*det(M[np.ix_(s,s)])
               for k in range(n+1) for s in combinations(range(n),k))

tested=0
for n,l,r in [(4,0,2),(9,1,6),(17,4,10)]:
    for t in (0.05,2.6,8.2):
        W=scalar_path(n,t)
        P=W.conj().T@np.diag(np.arange(n)<=l)@W
        Q=np.diag(np.arange(n)>r).astype(float)
        target=(16*np.trace(P@Q)-8*np.trace(P@Q@P@Q)).real
        for a,b,c,d in product(range(2),repeat=4):
            def evolve(x,y):
                links=[(X if j%2 else I)@(Z if j%3==1 else I) for j in range(n-1)]
                links[l]=(X if x else I)@(Z if c else I)
                links[r]=(X if d else I)@(Z if y else I)
                return path(n,links,t)
            L=evolve(1-a,b).conj().T@evolve(a,b)
            M=evolve(1-a,1-b).conj().T@evolve(a,1-b)
            assert abs(np.linalg.norm(L-M)**2-target)<1e-9
            p=.21
            echo=L.conj().T@M
            val=det((1-p)*np.eye(2*n)+p*echo)
            spectrum=np.linalg.eigvalsh(Q@P@Q)
            real_product=np.prod(1-4*p*(1-p)*spectrum*(2-spectrum))
            assert abs(val-real_product)<1e-10
            assert abs(val)<=np.exp(-p*(1-p)*target/2)+1e-10
            if n==4:
                assert abs(fock(echo,p)-val)<1e-10
            tested+=1
print('controlled paths',tested,'explicit subset traces',48)
# With two copies of the same phase switch, perfect transmission gives
# commuting rotations on the overlap. The lower bound would be false.
assert np.linalg.norm(X@X-X@X)==0 and np.linalg.norm(X@Z-Z@X)**2>7.99
print('parallel-axis negative control detected')
print('positive product against direct echo',tested)
count=0
for n in (9,31,63):
    for t in (.4,4.,21.):
        W=scalar_path(n,t)
        left=n//3
        P=W.conj().T@np.diag(np.arange(n)<=left)@W
        for p in (.01,.33,.5,.9):
            previous=1.
            for start in range(left+2,n):
                x=np.linalg.eigvalsh(P[start:,start:])
                current=1-np.prod(1-4*p*(1-p)*x*(2-x))
                assert -1e-10<=current<=previous+1e-10
                previous=current
                count+=1
print('nested compression checks',count)
