"""Local analytic and numerical checks. Requires numpy, scipy, mpmath."""
from fractions import Fraction as F
from math import sqrt
import numpy as np
import scipy.linalg as la
import mpmath as mp

# Unnormalized orthogonal contrasts. Column j is base[j].
def directions(m):
    a=list(range(m)); base=[[1]*m]
    for i in range(1,m):
        v=[0]*m
        for k in a:v[k]=-1
        j=a.pop(0 if i%2 else -1)
        v[j]=len(a)
        base.append(v)
    return base
def corr(a,b,k):return sum(x*y for x,y in zip(a,b[k:]))
def exact(m):
    C=directions(m)
    for i,a in enumerate(C):
        for j,b in enumerate(C):
            if i!=j:assert corr(a,b,0)==0
            if abs(i-j)>2:assert corr(a,b,1)==0
    A=[[F(corr(a,a,k),corr(a,a,0)) for a in C] for k in range(m)]
    for k in range(1,m):
        assert A[k][0]==F(m-k,m)
        assert A[k][1]==-F(k,m*(m-1))
        assert corr(C[0],C[1],k)+corr(C[1],C[0],k)==2*k-m
    for k,y in enumerate(A):
        a0=sum(y)/m
        B=[l*(sum(y[:m-l+1])-(m-l)*a0) for l in range(m+1)]
        a=[a0]+[B[i+1]-2*B[i]+B[i-1] for i in range(1,m)]
        assert a==[int(j==k) for j in range(m)]
for m in range(2,33):exact(m)
print("Exact rational bandwidth, correlations and inverse traces passed: m=2,...,32")

mp.mp.dps=130
m=4; n=6; eps=1/mp.mpf(4096*m**9)
C=mp.matrix(directions(m)).T
for i in range(m):C[:,i]=C[:,i]/mp.norm(C[:,i])
S=mp.matrix(m)
for i in range(m-1):S[i,i+1]=1
J=C.T*S*C
pole=[-1+eps*z/5 for z in [0,2+1j,-2+3j,1-2j]]
pole+=[mp.mpc("-.88",".073"),mp.mpc("-1.08","-.062")]
# physical positions 0..5 in the active array
core=[0,2,4,5]; tail=[1,3]
K=mp.matrix(n)
for i,u in enumerate(core):
    for j,v in enumerate(core):K[u,v]=J[i,j]-int(i==j)
for i,u in enumerate(tail):K[u,u]=pole[m+i]

def power(K):
    U=mp.eye(n); residual=mp.matrix(n,1); derivative=mp.matrix(n)
    for k in range(n):
        for i in range(n):derivative[k,i]=U[i,i]
        U=U*K
        residual[k]=(sum(U[i,i] for i in range(n))-sum(z**(k+1) for z in pole))/(k+1)
    return residual,derivative
def correct(K):
    K=K.copy()
    for i in range(12):
        r,V=power(K)
        if mp.norm(r)<mp.mpf("1e-115"):return K
        K-=mp.diag(list(mp.lu_solve(V,r)))
    raise ValueError("Newton residual")
K=correct(K)
assert max(abs(K[u,u]+1-J[i,i]) for i,u in enumerate(core))<1/mp.mpf(128*m**5)
K[1,3]=K[3,1]=mp.mpc(".003",".001")
K=correct(K)
K0=K.copy()
K[0,1]=K[1,0]=mp.mpc("1e-16","-2e-16")
K=correct(K)
assert mp.norm(K-K0)<mp.mpf(".01")/m**6
# Recover all poles by their characteristic polynomials. Ordinary
# machine-precision eigenvalues of this near-defective core are unreliable.
for i,z in enumerate(pole):
    denom=mp.fprod(z-t for t in pole if t!=z)
    N=z*mp.eye(n)-K
    assert abs(mp.det(N)/denom)<mp.mpf("1e-70")
    for a in (0,2):
        P=mp.eye(n)
        for j,t in enumerate(pole):
            if j!=i:P=P*(K-t*mp.eye(n))/(z-t)
        res=(P[a,a]+P[1,1]+P[a,1]+P[1,a])/2
        assert abs(res)>mp.mpf('1e-12')
        if i<m:assert abs(res)>(2*eps)**(1-m)/(8*m)
print("130 decimal working digits, 6 prescribed poles, both probes see all poles")
# Direct physical generator on the total-one sector.
K=np.array(K.tolist(),dtype=complex)
D=-(K+K.conj().T)/2
H=(K.conj().T-K)/(2j)
assert la.eigvalsh(D)[0]>=1/(8*m*m)
R=la.cholesky(2*D)
def block(A):return la.block_diag([[0]],A)
def unit(j):
    a=np.zeros(n+1);a[j]=1;return a
def E(i,j):return np.outer(unit(i),unit(j))
def gen(eta,om,angle):
    jumps=[np.outer(unit(j),np.r_[0,row]) for j,row in enumerate(R)]
    jumps+=[sqrt(2*eta)*E(j,j) for j in range(1,n+1)]
    H0=block(H+om*np.eye(n))
    I=np.eye(n+1)
    p=(unit(2)+np.sin(angle)*unit(1)+np.cos(angle)*unit(3))/sqrt(2)
    w=unit(1)-p; w/=la.norm(w)
    U=I-2*np.outer(w,w)
    h=U@H0@U.T
    L=-1j*(np.kron(I,h)-np.kron(h.T,I))
    for a in jumps:
        b=U@a@U.T
        d=b.conj().T@b
        L+=np.kron(b.conj(),b)-(np.kron(I,d)+np.kron(d.T,I))/2
    assert la.norm(L[:,0])<1.e-11 and la.svdvals(L)[-2]>1e-7
    # Column-major vectorization. |j><0| has index j.
    assert la.norm(L[n+1:,1:n+1])<1.e-10
    KK=K-(eta+1j*om)*np.eye(n)
    assert la.norm(L[1:n+1,1:n+1]-(U@block(KK)@U.T)[1:,1:])<1.e-11
    for t in [0,.7,3,7]:
        actual=la.expm(L*t)[1,1]
        expected=p[1:]@la.expm(KK*t)@p[1:]
        assert abs(actual-expected)<1e-10
    V=np.kron(U,U)
    return V.T@L@V
for eta in [0,.31]:
    for om in [0,.55]:
        a=gen(eta,om,0)
        for b in [.4,np.pi/2]:
            assert la.norm(gen(eta,om,b)-a)<1.e-10
print("12 full sector constructions, stationary nullity one, 48 signals verified")
from scipy.stats import poisson
for m in [16,64,256,1024,4096]:
    j=np.arange(m); w=poisson.pmf(j,m/2)
    ramp=w@(1-j/m)
    fast=w[0]-w@j/(m*(m-1))
    assert abs(ramp-.5)<=sqrt(.5/m)
    assert abs(fast)<=1/(m-1)+w[0]
    print("ideal core at half-time",m,round(float(ramp),7),round(float(fast),7))
