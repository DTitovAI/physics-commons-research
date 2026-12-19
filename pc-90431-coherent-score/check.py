"""Small exact-integration identities implemented numerically with NumPy."""
import numpy as np
from math import comb, sqrt
rng = np.random.default_rng(90431)
def herm(d):
    a = rng.standard_normal((d,d)) + 1j*rng.standard_normal((d,d))
    a += a.conj().T
    return a / np.linalg.norm(a,2)
def split(n,k):
    # Embed Sym^(n+k) C^2 into Sym^n tensor Sym^k, in occupation coordinates.
    E = np.zeros(((n+1)*(k+1),n+k+1))
    for i in range(n+1):
        for j in range(k+1):
            E[i*(k+1)+j,i+j] = sqrt(comb(n,i)*comb(k,j)/comb(n+k,i+j))
    assert np.linalg.norm(E.T @ E-np.eye(n+k+1)) < 1e-12
    return E
def prod_symbol(a,b):
    E = split(len(a)-1,len(b)-1)
    return E.T @ np.kron(a,b) @ E
def toeplitz(n,a):
    # Integral V_n^* <u^k|a|u^k> V_n by the symmetric resolution at n+k.
    k = len(a)-1
    e = split(n,k).reshape(n+1,k+1,n+k+1)
    return (n+1)/(n+k+1)*np.einsum('irz,jlz,lr->ij',e,e,a)
def by_grid(n,a):
    # Direct sphere integral over squared modulus and relative phase.
    k = len(a)-1
    d = n+k+1
    x,w = np.polynomial.legendre.leggauss(d)
    w = np.repeat(w/(2*d),d)
    u = np.sqrt((1+np.repeat(x,d))/2)
    v = np.tile(np.exp(2j*np.pi*np.arange(d)/d),d)*np.sqrt((1-np.repeat(x,d))/2)
    def tensor(m):
        return np.stack([sqrt(comb(m,l))*u**(m-l)*v**l for l in range(m+1)])
    p,q = tensor(n),tensor(k)
    weights = np.einsum('iu,iu->u',q.conj(),a @ q)
    return (n+1)*(p*(w*weights)) @ p.conj().T
count = 0
for n in (1,2,3,5,8,11,16):
    for k in sorted(set([1,n//2 or 1,n//2+1,n])):
        a = herm(k+1)
        B = prod_symbol(np.eye(n-k+1),a)
        T = toeplitz(n,a)
        assert np.linalg.norm(T-by_grid(n,a)) < 2e-11
        U = toeplitz(n,prod_symbol(a,a))
        residual = B @ B-B @ T-T @ B+U
        lo,hi = np.linalg.eigvalsh(residual)[[0,-1]]
        assert lo > -2e-11
        assert hi <= min(4,(n+1)/(n-k+1)-1)+2e-11
        count += 1
print('Coherent sphere integral and squared error bound, complex Hermitian cases:',count)
# A symmetric but entangled input to test reduced-space conjugation.
for n in (2,3,5,6):
    k = n//2
    A = herm(2**k)
    from itertools import product,combinations
    def place(Y,subset):
        order=list(subset)+[i for i in range(n) if i not in subset]
        inds=np.arange(2**n).reshape([2]*n).transpose(order).ravel()
        out=np.empty((2**n,2**n),complex)
        out[np.ix_(inds,inds)]=np.kron(Y,np.eye(2**(n-k)))
        return out
    # Make the k-site input symmetric before averaging over subsets.
    from itertools import permutations
    symA = 0
    for perm in permutations(range(k)):
        idx=np.arange(2**k).reshape([2]*k).transpose(perm).ravel()
        symA=symA+A[np.ix_(idx,idx)]
    from math import factorial
    symA /= factorial(k)
    B=sum(place(symA,S) for S in combinations(range(n),k))/comb(n,k)
    psi=np.zeros((2**n,2**n),complex)
    a=rng.normal(size=4**n)+1j*rng.normal(size=4**n)
    for i in range(2**n):
        for j in range(2**n):
            occ=sorted([2*((i>>t)&1)+((j>>t)&1) for t in range(n)])
            psi[i,j]=a[sum(v*4**t for t,v in enumerate(occ))]
    psi/=np.linalg.norm(psi)
    u=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
    u/=np.linalg.norm(u)
    w=u
    for _ in range(n-1):w=np.kron(w,u)
    assert abs(np.vdot(w,B @ psi)-np.vdot(w,place(symA,range(k)) @ psi))<2e-11
print('Symmetric purification compression identity: 4 sizes')
# Example with imperfect stability. Uniform null and a diagonal alternative.
for j,k in product(range(1,20),repeat=2):
    for x,y in product(range(-j,j+1,2),range(-k,k+1,2)):
        gap=abs(x)**(1/3)+abs(y)**(1/3)-abs(x+y)**(1/3)
        assert -1e-12<=gap<=2*(j+k)**(1/3)+1e-12
print('Diagonal loss example, all 361 splits up to 19+19: passed')
print('These are diagnostic checks, not a validation of the asymptotic theorem.')
