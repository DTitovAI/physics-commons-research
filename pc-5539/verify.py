"""Small independent checks of PC-5539. Python 3.10+ and NumPy.
Dense reference computations deliberately use exponential space.
No extrapolation from these experiments is used for the theorem.
"""
import math
import itertools
from fractions import Fraction as F
import numpy as np

I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
norm=np.linalg.norm
def kron(seq):
    x=np.array([[1.]])
    for m in seq:x=np.kron(x,m)
    return x
def expH(G,b):
    e,V=np.linalg.eigh(G)
    return (V*np.exp(-b*e))@V.conj().T
def unit(x):return x/norm(x)
def fold(A,n):
    return A.reshape((2,)*(2*n)).transpose([j for i in range(n) for j in (i,i+n)]).reshape((4,)*n)
def unfold(z):
    n=z.ndim
    return z.reshape((2,)*(2*n)).transpose(list(range(0,2*n,2))+list(range(1,2*n,2))).reshape(2**n,2**n)
def terms(ids):
    out=[]
    for j in ids:out.append((0.17+.03*j,{j:[Z,Y,X][j%3]}))
    for i,j in itertools.combinations(ids,2):
        out.append((.78/(j-i)**2.4,{i:X if i%2==0 else Z,j:Y if j%2 else X}))
    return out
def mat(ts,ids):
    return sum((a*kron([p.get(i,I) for i in ids]) for a,p in ts),np.zeros((2**len(ids),)*2,complex))
def filt(G,V,b):
    e,S=np.linalg.eigh(G)
    gap=.5*b*(e[:,None]-e[None,:])
    h=np.divide(np.tanh(gap),gap,out=np.ones_like(gap),where=gap!=0)
    return S@(h*(S.conj().T@V@S))@S.conj().T

# Exact multiplier vs the probability-mixture quadrature of the proof.
def response(freq,b,count,bins):
    r=np.arange(1,count+1,2,dtype=float)
    rate=np.pi*r/b
    T=6*b
    left=np.arange(bins)*T/bins
    w=np.zeros(bins)
    for block in np.array_split(np.arange(len(rate)),20):
        w+=((8/(np.pi*r[block])**2)*(-np.expm1(-rate[block]*T/bins)))@np.exp(-np.outer(rate[block],left))
    return np.cos(np.outer(np.array(freq),left+.5*T/bins))@w
freq=[0.,.3,3.,9.]
for b in [.35,1.,3.]:
    val=response(freq,b,2000,2400)
    expected=np.array([1. if t==0 else math.tanh(b*t/2)/(b*t/2) for t in freq])
    assert np.max(abs(val-expected))<.0006
print('Filter mixture including zero frequency PASS')

n=4; ids=list(range(n))
H=mat(terms(ids),ids)
V=mat([(a,p) for a,p in terms(ids) if min(p)<2<=max(p)],ids)
for G in [np.zeros_like(H), H, H-.47*V]:
    for b in [.4,1.7,3.]:
        A=expH(G,b)
        K=filt(G,V,b)
        numerical=(expH(G+1e-5*V,b)-expH(G-1e-5*V,b))/2e-5
        assert norm(numerical+b/2*(K@A+A@K))<2e-8*norm(A)
print('Half-temperature anticommutator versus centered differences PASS')

# MPS cores are (left, paired site, right). Truncate a true MPS, with
# right orthogonalization to expose Schmidt values in a small matrix.
def dense(cores):
    a=cores[0][0]
    for c in cores[1:]:a=np.tensordot(a,c,axes=1)
    return a[...,0]
def reduce_mps(cores,D):
    w=cores.copy()
    for i in range(len(w)-1,0,-1):
        l,_,r=w[i].shape
        q,a=np.linalg.qr(w[i].reshape(l,-1).conj().T)
        w[i]=q.conj().T.reshape(-1,4,r)
        w[i-1]=w[i-1]@a.conj().T
    for i in range(len(w)-1):
        l,_,r=w[i].shape
        U,s,Vh=np.linalg.svd(w[i].reshape(l*4,r),full_matrices=False)
        k=min(D,len(s))
        w[i]=U[:,:k].reshape(l,4,k)
        w[i+1]=np.tensordot(s[:k,None]*Vh[:k],w[i+1],axes=1)
    return w
def add(a,b):
    if len(a)==1:return [a[0]+b[0]]
    v=[np.concatenate([a[0],b[0]],axis=2)]
    for x,y in zip(a[1:-1],b[1:-1]):
        c=np.zeros((x.shape[0]+y.shape[0],4,x.shape[2]+y.shape[2]),complex)
        c[:x.shape[0],:,:x.shape[2]]=x
        c[x.shape[0]:,:,x.shape[2]:]=y
        v.append(c)
    return v+[np.concatenate([a[-1],b[-1]],axis=0)]
def gates(w,ts,t,steps,copy,cap):
    for _ in range(steps):
        for a,p in (reversed(ts) if copy else ts):
            u=[]
            for i,c in enumerate(w):
                P=p.get(i,I)
                T=np.kron(I,P.T) if copy else np.kron(P,I)
                u.append(np.einsum('xy,iyj->ixj',T,c))
            u[0]*=1j*np.sin(a*t/steps)
            v=w.copy();v[0]=v[0]*np.cos(a*t/steps)
            w=reduce_mps(add(v,u),cap)
    return w
rng=np.random.default_rng(620)
initial=[unit(rng.normal(size=(1,4,1))+1j*rng.normal(size=(1,4,1))) for i in ids]
A=unfold(dense(initial))
for t,copy in [(0.31,False),(-.4,True)]:
    U=expH(H,-1j*t)
    exact=A@U if copy else U@A
    err=[norm(unfold(dense(gates(initial,terms(ids),t,r,copy,16)))-exact) for r in [2,8,32]]
    assert err[2]<err[0]/10 and err[1]<err[0]
    cut=gates(initial,terms(ids),t,4,copy,2)
    assert max(c.shape[-1] for c in cut)<=2 and norm(dense(cut))<=1+1e-9
print('Nonadjacent product gates on both legs and compressed MPS sweeps PASS')

def tt(z,D):
    # Return the dense result of a left-to-right Schmidt sweep.
    prefix=np.ones((1,1))
    for _ in range(z.ndim-1):
        M=z.reshape(prefix.shape[1]*4,-1)
        U,s,Vh=np.linalg.svd(M,full_matrices=False)
        h=min(D,len(s))
        prefix=np.kron(prefix,np.eye(4))@U[:,:h]
        z=s[:h,None]*Vh[:h]
    return (prefix @ z.reshape(prefix.shape[1],4)).reshape((4,)*int(round(math.log(prefix.shape[0]*4,4))))
def build(ids,b,r,D):
    G=mat(terms(ids),ids)
    if len(ids)==1:return unit(expH(G,b))
    h=len(ids)//2
    l=build(ids[:h],b,r,D);v=build(ids[h:],b,r,D)
    A=np.kron(l,v)
    V=mat([(a,p) for a,p in terms(ids) if min(p)<ids[h]<=max(p)],ids)
    for j in range(r):
        K=filt(G+(j/r-1)*V,V,b)
        A=unfold(tt(fold(A-b/(2*r)*(K@A+A@K),len(ids)),D))
    return unit(A)
for b in [.6,1.8]:
    target=unit(expH(H,b))
    err=[norm(build(ids,b,r,16)-target) for r in (8,32,128)]
    assert err[-1]<err[0]/9 and err[1]<err[0] and err[-1]<.018
    print('4 sites, beta=%.1f, merge errors for N=8,32,128:'%(2*b),*(f'{e:.5f}' for e in err))
    assert norm(build(ids,b,64,4)-target)<.2
print('Balanced recursion with dense spectral filter as reference PASS')

# Rational Jacobi compression on a real example, independent of the SVD code.
def mul(A,B):
    return [[sum(u*v for u,v in zip(row,col)) for col in zip(*B)] for row in A]
def tr(A):return list(map(list,zip(*A)))
def identity(m):return [[F(i==j) for j in range(m)] for i in range(m)]
M=[[F(t,16) for t in row] for row in [[10,1,1,2],[5,6,-1,0],[0,6,5,8],[4,7,0,3]]]
G=mul(M,tr(M));m=len(G);D=3
R2=sum(G[i][i] for i in range(m))
def off(G):return sum(x*x for i,row in enumerate(G) for j,x in enumerate(row) if i!=j)
Q=identity(m)
for _ in range(500):
    if off(G)<=(R2/D)**2:break
    i,j=max(itertools.combinations(range(m),2),key=lambda z:abs(G[z[0]][z[1]]))
    for a in range(100*m*D+1):
        t=F(a,100*m*D)
        c,s=(1-t*t)/(1+t*t),2*t/(1+t*t)
        new=(c*c-s*s)*G[i][j]+s*c*(G[j][j]-G[i][i])
        if 2*abs(new)<=abs(G[i][j]):break
    else:raise ValueError('rotation')
    U=identity(m);U[i][i]=U[j][j]=c;U[i][j]=-s;U[j][i]=s
    old=off(G)
    G=mul(tr(U),mul(G,U));Q=mul(Q,U)
    assert off(G)<=(1-F(3,2*m*m))*old
else:raise ValueError('sweep failed')
assert Q!=identity(m) and mul(tr(Q),Q)==identity(m)
pick=sorted(range(m),key=lambda j:G[j][j],reverse=True)[D:]
assert all(G[j][j]<=R2/D for j in pick)
assert off(G)<=(R2/D)**2 and G==mul(mul(tr(Q),M),tr(mul(tr(Q),M)))
print("Exact rational Jacobi contraction and discarded Gram bound PASS")

for theta in [.15,.75,1]:
    for cap in [1,3,9]:
        for _ in range(10):
            x,y=[unit(rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))) for _ in range(2)]
            u,s,h=np.linalg.svd(x,full_matrices=False)
            kept=(u[:,:cap]*s[:cap])@h[:cap]
            p=2/(1+theta)
            S=norm(np.linalg.svd(y,compute_uv=False),ord=p)
            assert norm(kept-y)**2<=norm(x-y)**2-norm(x-kept)**2+2*S*(2/cap)**(theta/2)+1e-11
print("Reference-distance inequality PASS. The polynomial guarantee is analytic.")

# An end-to-end merge without exact many-body filtering. For two sites the
# inner cap 4 is exact, while earlier tests also exercise lossy truncations.
# These numerical budgets are illustrative, not the conservative proof caps.
def scale(w, a):
    return [a*w[0], *w[1:]]
def apply_pair(w, V, copy):
    a,p=V
    out=[]
    for i,c in enumerate(w):
        L=np.kron(I,p[i].T) if copy else np.kron(p[i],I)
        out.append(np.einsum('xy,iyj->ixj',L,c))
    return scale(out,a)
def merge_pair(b, N, bins, steps, odds):
    ts=terms([0,1])
    a,p=ts[-1]
    w=[unit(expH(c*op[i],b)).reshape(1,4,1) for i,(c,op) in enumerate(ts[:-1])]
    r=np.arange(1,odds+1,2)
    dt=3*b/bins
    q=np.pi*r/b
    mass=(4/(np.pi*r)**2)*(-np.expm1(-q*dt))
    weights=[mass @ np.exp(-q*j*dt) for j in range(bins)]
    for i in range(N):
        G=ts[:-1]+[(a*i/N,p)]
        rev=G[::-1]
        out=w
        for j,weight in enumerate(weights):
            for sign in (-1,1):
                t=(j+.5)*dt*sign
                for copy in [False,True]:
                    v=gates(w,rev if copy else G,-t if copy else t,steps,copy,4)
                    v=apply_pair(v,ts[-1],copy)
                    v=gates(v,G if copy else rev,t if copy else -t,steps,copy,4)
                    out=reduce_mps(add(out,scale(v,-b*weight/(2*N))),4)
        w=out
    return unit(unfold(dense(w)))
b=.7
pair_target=unit(expH(mat(terms([0,1]),[0,1]),b))
errs=[norm(merge_pair(b,*params)-pair_target) for params in [(3,4,1,21),(12,12,2,191)]]
print("Two-site MPS merge with mixture bins and product gates:",*(f"{e:.6f}" for e in errs))
assert errs[1]<errs[0]/2 and errs[1]<.02
print("End-to-end finite example PASS")
