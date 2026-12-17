from collections import defaultdict
def word(v):
 u=[]
 for a in v:
    if u:
        if u[-1]==a:continue
        if (u[-1]-a)%5 in [2,3]:return None
    u.append(a)
 return tuple(u)
class P(dict):
 def __add__(a,b):
    if type(b)==int:b=P({():b})
    out=P(a)
    for t,q in b.items():out[t]=out.get(t,0)+q
    return P((k,v)for k,v in out.items()if v)
 __radd__=__add__
 def __mul__(a,b):
    if type(b)==int:b=P({():b})
    out=defaultdict(int)
    for x,v in a.items():
        for y,w in b.items():
            z=word(x+y)
            if z is not None:out[z]+=v*w
    return P((k,v)for k,v in out.items()if v)
 __rmul__=__mul__
 def __sub__(a,b):return a+(-1)*b
 def adj(a):return P((k[::-1],v)for k,v in a.items())
A=lambda i:P({(i%5,):1})
C=lambda i:A(i)*A(i+1)-A(i+1)*A(i)
S=sum(A(i)for i in range(5))
F=4*sum(C(i).adj()*C(i+1)for i in range(5))
B=sum(C(i)for i in range(5))
J=S*(S-1)*(S-1)*(S-2)
R=F+F.adj()-2*B.adj()*B-2*J
assert not R
assert len(J)==60 and all(v==2*len(w)-7 for w,v in J.items())
print('identity (4) exact, 20 negative and 40 positive reduced words')

from fractions import Fraction as Q
from itertools import product
import numpy as np
from math import sqrt
for mask in product([0,1],repeat=5):
    if any(mask[i]*mask[(i+2)%5] for i in range(5)):continue
    w=[Q(1)]
    for i in range(1,5):w.append(w[-1]*Q(6-2*mask[i],5))
    assert w[0]<=w[4]*Q(6-2*mask[0],5)
    assert all(Q(2,5)<=a<=3 for a in w)
eta=Q(1,10**6)
assert 256+1024*eta+3*(64+64*eta)<500
assert 2000*eta*2<Q(7,1000)
print('weight cycles and scalar error budgets verified with rational arithmetic')

# Zhang-Cui construction, #2448, construction.md. Diagnostic only.
a,b=.53031,.07725
r=(2*b-1)*(a*a+a-1)/(2*(a-b))
q=(1-2*a)*(b*b+b-1)/(2*(a-b))
X=np.array([[a,sqrt(r),0],[-sqrt(r),-.5,sqrt(q)],[0,-sqrt(q),b]])
vals=np.concatenate([np.linalg.eigvalsh(np.eye(3)+z*X+z.conjugate()*X.T)
                     for z in np.exp(2j*np.pi*np.arange(5)/5)])
def sqscore(X):
    p=np.linalg.svd(X,compute_uv=False)**2
    assert max(p)<1+1e-10
    return max(0.,max(p*(1-p)))
assert vals.min()>-1e-13 and sum(vals>1e-11)==10
m=sqscore(X)
assert (vals.max()-2)/m>1.06787183
assert a*a*(1-a*a)>3*m
print('cyclic ratio %.9f  original M %.8f  top-ray M %.8f'%((vals.max()-2)/m,m,a*a*(1-a*a)))

# Check (6)-(10) on explicit original and modified Gram matrices.
# Use sparse layer labels so the true b, L, rho occur without exponential size.
# Prescribed banded filtrations test the estimates, not the size recurrence.
rng=np.random.default_rng(2701)
adj=lambda a:a.conj().T
def power(X,p):
    d,U=np.linalg.eigh(X)
    assert min(d)>0
    return (U*d**p)@adj(U)
def stress(L,exact=False):
    layer=np.array([0,1,2,L//2,L//2+1,L//2+2,L-2,L-1,L,L+1])
    band=abs(layer[:,None]-layer[None,:])<=1
    n=len(layer)
    k=n-1
    e=np.eye(n)
    retain=e[:,:k]
    z=(1+1e-6)**np.minimum(0.,layer-L)
    theta=np.pi/2*(z-z[0])/(1-z[0])
    c=np.cos(theta)
    c[-2:]=0
    s=np.sin(theta)
    def sample():
        M=(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))*band
        return M/np.linalg.norm(M,2)
    cols=np.eye(2*n+1,dtype=complex)
    left=cols[:,:n]
    other=cols[:,n:-1]
    extra=cols[:,[-1]]
    C=[];B=[];right=[];X=[]
    for i in range(5):
        scale=0 if exact and i in (0,4) else .012
        T=scale*sample()
        M=sample()
        A=e if exact and i==0 else .915*e+.016*(M+adj(M))
        C.append(T)
        B.append(A)
        R=left@T+other@power(e-adj(T)@T,.5)
        right.append(R)
        X.append(left@A@adj(R)+(0 if exact and i==0 else .11)*extra@adj(extra))
        assert np.linalg.norm((c[:,None]-c[None,:])*T/(z[:,None]*z[None,:]),2)<=32e-6*scale
        assert np.linalg.norm((s[:,None]-s[None,:])*T/z[None,:],2)<=8e-6*scale
    def gram(edges):
        N=len(edges[0])
        G=np.eye(5*N,dtype=complex)
        for i,V in enumerate(edges):
            j=(i+1)%5
            G[i*N:i*N+N,j*N:j*N+N]=V
            G[j*N:j*N+N,i*N:i*N+N]=adj(V)
        assert np.linalg.eigvalsh(G).min()>-2e-11
        return G
    G=gram(X)
    Y=[];normal=[];Z=[]
    for i in range(5):
        T=np.hstack([(right[i-1]-left@C[i-1])@(c[:,None]*retain),
                     left@(c[:,None]*retain),extra])
        Y.append(T)
        normal.append(power(adj(T)@T+np.diag(np.r_[s[:k]**2,s[:k]**2,0]),-.5))
    edge=np.zeros((2*k+1,2*k+1))
    edge[k:2*k,:k]=np.diag(s[:k]**2)
    for i in range(5):
        j=(i+1)%5
        Z.append(normal[i]@(adj(Y[i])@X[i]@Y[j]+edge)@normal[j])
        assert sqscore(Z[-1])<=(1+z[0]**2)*sqscore(X[i])+4e-12
    gram(Z)
    # Arbitrary original witnesses in the retained seeds.
    U=[np.zeros(2*k+1,complex) for _ in range(5)]
    for v in U:v[[0,k,-1]]=rng.normal(size=3)+1j*rng.normal(size=3)
    y=np.concatenate([t@v for t,v in zip(Y,U)])
    ynew=np.concatenate([np.linalg.solve(t,v) for t,v in zip(normal,U)])
    assert abs(np.vdot(y,G@y)-np.vdot(ynew,gram(Z)@ynew))<1e-10
    assert abs(np.vdot(y,y)-np.vdot(ynew,ynew))<1e-10

for L in [700000,1600000,12000000]:
    for j in range(7):stress(L,j==0)
print('21 banded complex Gram tests including zero scores, noncommuting blocks and terminal truncation passed')
