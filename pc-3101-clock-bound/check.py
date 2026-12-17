"""Direct finite Gibbs tests, without projecting onto legal words.
0=00, 1=11, 2=10 red, 3=10 blue. Complex phase gates, d=1.
"""
import numpy as np
from math import log
from itertools import product
from collections import defaultdict

def left(x):return int(x!=0)
def right(x):return int(x==1)

def flags(w):
    return (left(w[0]),right(w[-1]))+tuple((right(x),left(y)) if right(x)!=left(y) else () for x,y in zip(w,w[1:]))
def penalty(w):
    t=flags(w)
    return 1-t[0]+t[1]+sum(bool(a) for a in t[2:])

def arm(n,ws,side):
    idx={w:i for i,w in enumerate(ws)}
    hops=[np.zeros((len(ws),len(ws)),complex) for _ in range(n-1)]
    h=np.diag([penalty(w) for w in ws]).astype(complex)
    for i,w in enumerate(ws):
        if w[0]==2:
            j=idx[(3,)+w[1:]]
            v=np.zeros(len(ws))
            v[i],v[j]=2,-1
            h+=np.outer(v,v)/5
        for k in range(n-1):
            if w[k]>=2 and w[k+1]==0:
                other=w[:k]+(1,w[k])+w[k+2:]
                j=idx[other]
                v=np.zeros(len(ws),complex)
                a=.7+.05*(side+k)
                b=1.0/(n**.5 if k==n-2 else 1.)
                v[i],v[j]=a,-b*np.exp(.731j*(w[k]+k+2*side))
                hops[k]+=np.outer(v,v.conj())
    return h,hops
def link(l,r):
    ix={(u,v):i for i,(u,v) in enumerate(product(l,r))}
    V=np.zeros((len(ix),len(ix)),complex)
    for (u,v),i in ix.items():
        if min(u[-1],v[-1])>=2:
            V[i,i]=1
            if u[-1]==v[-1]:
                j=ix[(u[:-1]+(5-u[-1],),v[:-1]+(5-v[-1],))]
                V[i,i]=.5
                V[i,j]=-.5
    return V
def kron_sum(A,B):
    return np.kron(A,np.eye(len(B)))+np.kron(np.eye(len(A)),B)
def heat(H,beta):
    return np.exp(-beta*np.linalg.eigvalsh(H)).sum()
def entropy(M):
    e=np.linalg.eigvalsh(M)
    assert e[0]>-1.e-11
    e=e[e>1.e-14]
    return -sum(e*np.log(e))
def reduced(rho,sites,N):
    order=sites+[x for x in range(N) if x not in sites]
    order+= [x+N for x in order]
    k=4**len(sites)
    b=4**N//k
    return np.einsum('ijkj->ik',rho.reshape((4,)*(2*N)).transpose(order).reshape(k,b,k,b))
def test_full():
    n=2
    ws=list(product(range(4),repeat=n))
    l,[a]=arm(n,ws,0)
    r,[b]=arm(n,ws,1)
    H0=kron_sum(l+a,r+b)
    H=H0+link(ws,ws)
    e,Q=np.linalg.eigh(H)
    places=[0,1,3,2]
    count=0
    for beta in (.2,1.,4.,32.):
        w=np.exp(-beta*e)
        rho=(Q*(w/sum(w)))@Q.conj().T
        S=entropy(rho)
        for bits in product([0,1],repeat=3):
            y=(0,)+bits
            if not sum(y):continue
            A=[places[i] for i,j in enumerate(y) if j]
            B=[i for i in range(4) if i not in A]
            la,rb=y[0]!=y[1],y[2]!=y[3]
            Hc=kron_sum(l if la else l+a,r if rb else r+b)
            I=entropy(reduced(rho,A,4))+entropy(reduced(rho,B,4))-S
            assert I>=-1.e-9 and I<=log(heat(Hc,beta)/sum(w))+(la+rb)*log(4)+1.e-9
            assert heat(Hc,beta)<=np.exp((la+rb)*2)*heat(H0,beta)+1.e-9
            count+=1
    print("full 256-dimensional state, cuts x temperatures:",count)
def sectors():
    n=3
    groups=defaultdict(list)
    for w in product(range(4),repeat=n):groups[flags(w)].append(w)
    parts=[[arm(n,g,s) for g in groups.values()] for s in [0,1]]
    size=cases=0
    for i,l in enumerate(groups.values()):
        for j,r in enumerate(groups.values()):
            size+=len(l)*len(r)
            x,xp=parts[0][i]
            y,yp=parts[1][j]
            H0=kron_sum(x+sum(xp),y+sum(yp))
            H=H0+link(l,r)
            shift=penalty(l[0])+penalty(r[0])
            J=np.eye(len(H))*shift
            for beta in (.1,2.,25.):
                ratio=log(heat(H0-J,beta)/heat(H-J,beta))
                assert -1.e-10<=ratio<=2*log(2)+beta*4*np.pi**2/(n-1)**2
                if len(l)<2*n and len(r)<2*n:
                    assert ratio<=2*log(2)+1.e-8
                cases+=1
    assert size==4**(2*n)
    print("all",size,"words, sector pairs:",len(groups)**2,"trace comparisons:",cases)
if __name__=='__main__':
    test_full()
    sectors()
