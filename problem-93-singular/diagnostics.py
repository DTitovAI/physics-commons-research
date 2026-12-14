"""Floating-point cross-checks of the reductions. Requires NumPy."""
from itertools import combinations, combinations_with_replacement, permutations
from math import factorial, prod
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")

rng = np.random.default_rng(93580)
TOL = 2e-11


def gaussian(n,m):
    return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))


def unit(n):
    return np.linalg.qr(gaussian(n,n))[0]


def per(a):
    return sum(prod(a[i,j] for i,j in enumerate(p)) for p in permutations(range(len(a))))


def adj(d):
    return np.array([[per(np.delete(np.delete(d,i,axis=0),j,axis=1))
                      for i in range(3)] for j in range(3)])


def sv(a):
    return np.linalg.svd(a,compute_uv=False)


def remove(row):
    return np.column_stack([row[j]*np.eye(4)[:,i]+row[i]*np.eye(4)[:,j]
                            for i in (0,1) for j in (2,3)])


def one(M):
    T,H,C,D = M[:4,:4],M[:4,4:],M[4:,:4],M[4:,4:]
    assert sv(M)[0] <= 1+TOL
    S = per(D)*T+H@adj(D)@C
    herald = [4,5,6]
    direct = np.array([[per(M[np.ix_([i]+herald,[j]+herald)]) for j in range(4)]
                       for i in range(4)])
    assert np.linalg.norm(S-direct)<TOL
    output = []
    for i in (0,1):
        for j in (2,3):
            Z = np.zeros((4,4),complex)
            for k,l in combinations_with_replacement(range(4),2):
                Z[k,l]=Z[l,k]=per(M[np.ix_([k,l]+herald,[i,j]+herald)])
            output.append(Z)
    v = np.linalg.svd(H,full_matrices=True)[0][:,-1].conj()
    assert np.linalg.norm(v@H)<TOL
    for f in (v,):
        err = np.linalg.norm(np.column_stack([f@Z for Z in output])-S@remove(f@T))
        assert err<TOL
    U,s,Vh = np.linalg.svd(D)
    u,v = U[:,0],Vh[0].conj()
    a,b = s[:2]
    def ab(x):
        p = min(abs(x)**2)
        return (a*b*b+(1-p)*(1+3*p)*b*(a-b)**2/2+1.5*p*(1-p)**2*(a-b)**3,
                a*b-2*p*b*(a-b))
    A,B = np.sqrt(np.array(ab(u))*np.array(ab(v)))
    assert abs(per(D))<=A+TOL
    assert sv(adj(D)-adj(a*np.outer(u,v.conj())))[0]<=B+TOL
    bound = A if A>=2*B else B+A*A/(4*B)
    assert sv(S)[1] <= bound+TOL
    if a*b<=.25+1e-14:
        assert bound<=4385/16384+TOL

    # Independent Bell-input expansion
    G = np.column_stack([(M[:,0]+M[:,1])/np.sqrt(2),
                          (M[:,2]+M[:,3])/np.sqrt(2),M[:,4:]])
    X,Y = G[:4,:],G[4:,:]
    pair = np.zeros((5,5),complex)
    for i,j in combinations(range(5),2):
        pair[i,j]=pair[j,i]=per(np.delete(Y,[i,j],axis=1))
    assert np.linalg.norm(X@pair@X.T-sum(output)/2)<TOL
    L,s,Rh=np.linalg.svd(Y)
    a,b=s[1]**2,s[2]**2
    k=1/3 if a<=3/8 else 1/7
    weights=[]
    for modes in combinations_with_replacement(range(3),3):
        w=abs(per(L[:,modes]))**2/prod(factorial(modes.count(i)) for i in range(3))
        weights.append((w,modes.count(1),modes.count(2)))
    assert abs(sum(w for w,_,_ in weights)-1)<TOL
    upper=(1+12*k/25)*sum(w*a**j*b**l/(1+k if j+l==0 else 1) for w,j,l in weights)
    assert np.linalg.norm(pair)**2/2<=upper+TOL
    assert 2*(1-a)*(1-b)*upper<=(2-a-b)/5+TOL
    return S,np.array(output),X,a,b


# Two independent sign filters plus a bypass, from the earlier #433 example.
M=np.eye(7)
M[1,1]=M[3,3]=1-np.sqrt(2)
M[4,4]=M[5,5]=.5
M[np.ix_([1,3],[4,5])]=np.array([[1,1],[1,-1]])/2**.75
M[4:6,:4]=M[:4,4:6].T
S,Z,X,a,b=one(M)
for j,(i,k) in enumerate((i,k) for i in (0,1) for k in (2,3)):
    target=np.zeros((4,4))
    target[i,k]=target[k,i]=(-1 if j==3 else 1)/4
    assert np.linalg.norm(Z[j]-target)<TOL
for v in (np.array([1.,0,0,0]),np.array([.6,0,.8j,0])):
    assert np.linalg.norm(S@remove(v@M[:4,:4])-remove(v)@np.diag([1,1,1,-1])/4)<TOL
assert sv(S)[1]>=.25-TOL
print("Known independent-arm gate: 40 equations, p=1/16. Pure and mixed missing directions passed.")
print("Product of top D singular values",sv(M[4:,4:])[:2].prod())

for j in range(96):
    M=unit(7+j%5)[:7,:7].copy()
    if j%4==0:
        M[4:,4:]=0
        M/=sv(M)[0]
    if j%4==1:
        M[4:,6]=0
        M/=sv(M)[0]
    if j%4==2:
        M[4:,4:]=unit(3)@np.diag([1,.25,.125])@unit(3)
        M/=sv(M)[0]
    one(M)
    R=unit(4)
    d=np.sort(rng.uniform(.01,1,4))
    N=R@np.diag(1/d)@R.conj().T
    U=unit(4)
    cost=np.trace(N@U@N.conj()@U.conj().T).real/4
    assert cost>=.5*(1/d[0]+1/d[1])-TOL
print("96 complex contractions, including zero permanent and zero block")
print("96 inverse Gram trace comparisons. These diagnostics do not prove the bounds.")
