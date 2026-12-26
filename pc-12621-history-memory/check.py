"""Finite shell identities and conditional sampling. Python 3 with NumPy."""
from math import comb, fsum
from fractions import Fraction
from itertools import product, combinations
import numpy as np

def ch(n,j):
    return comb(n,j) if 0 <= j <= n else 0

def kraw(n,d,j):
    return sum((-1)**a * ch(j,a)*ch(n-j,d-a) for a in range(d+1))/ch(n,d)

def fwht(z):
    z=z.copy()
    w=1
    while w<len(z):
        a=z.reshape(-1,2,w,z.shape[-1])
        left=a[:,0].copy()
        a[:,0]+=a[:,1]
        a[:,1]=left-a[:,1]
        w*=2
    return z/len(z)

def ensemble(r):
    rng=np.random.default_rng(17731+r)
    D=3*r
    b=.5
    lam=b/(15*D**.5)
    tau=b/(2*np.pi*lam**2*D)
    H=np.diag(np.r_[np.linspace(0,b,r),np.linspace(0,b,2*r)])
    H[:r,r:]=lam*rng.choice([-1,1],(r,2*r))
    H[r:,:r]=H[:r,r:].T
    w,v=np.linalg.eigh(H)
    x=np.zeros(D,complex)
    x[r:]=rng.normal(size=2*r)+1j*rng.normal(size=2*r)
    x/=np.linalg.norm(x)
    for mode,dt,y in [('sector',8*tau,x),('eigen',tau/2,v[:,D//2])]:
        U=(v*np.exp(-1j*w*dt))@v.T
        assert np.linalg.norm(U.conj().T@U-np.eye(D))<1e-11
        yield mode,U,y

def states(U,x,words,stepwise=True):
    # chronological order; last bit supplied separately, always 0
    R=len(U)//3
    z=np.broadcast_to(x,(len(words),len(x))).copy()
    for b in list(words.T)+[np.zeros(len(z),np.int8)]:
        z=z@U.T
        z[b==1,:R]=0
        z[b==0,R:]=0
        if stepwise:
            a=np.linalg.norm(z,axis=1)
            assert np.all(a>0)
            z/=a[:,None]
    return z[:,:R]/np.linalg.norm(z[:,:R],axis=1)[:,None]

def types(n,m,d,kind):
    rows=[]
    for t,i,j in product(range(m+1),range(n-d+1),range(d+1)):
        size=ch(m,t)*ch(n-d,i)*ch(d,j)
        den=1 if kind=='bits' else ch(n+m,t+i+j)*ch(n+m,t+i+d-j)
        rows.append((t,i,j,size/den))
    total=fsum(x[-1] for x in rows)
    return [(t,i,j,w/total)for t,i,j,w in rows]

def draw(n,m,d,kind,B,rng):
    rows=types(n,m,d,kind)
    idx=rng.choice(len(rows),size=B,p=[x[3]for x in rows])
    t,i,j=np.array([x[:3]for x in rows])[idx].T
    p=rng.random((B,n)).argsort(axis=1)
    a=((p<j[:,None])|((p>=d)&(p<d+i[:,None])))
    b=a^(p<d)
    suf=rng.random((B,m)).argsort(axis=1)<t[:,None]
    assert np.all((a!=b).sum(1)==d)
    return np.c_[a,suf],np.c_[b,suf]

def small():
    n,m=6,2
    words=np.array(list(product((0,1),repeat=n+m)),dtype=np.int8)
    _,U,x=next(ensemble(3))
    z=states(U,x,words)
    assert np.max(abs(z-states(U,x,words,False)))<2e-12
    K=abs(z.conj()@z.T)**2
    D=(words[:,None,:n]!=words[None,:,:n]).sum(2)
    ok=(words[:,None,n:]==words[None,:,n:]).all(2)
    w=np.array([1/ch(m+n,int(j))for j in words.sum(1)])
    wt=np.outer(w,w)
    P=(z[:,:,None]*z[:,None,:].conj()).reshape(len(z),-1)
    levels=[i.bit_count() for i in range(2**n)]
    for power in (1,2):
        for mode in ('bits','count'):
            spec=np.zeros(2**n)
            for a in range(2**m):
                ids=np.arange(a,len(z),2**m)
                g=P[ids] if power==1 else (P[ids,:,None]*P[ids,None,:]).reshape(len(ids),-1)
                if mode=='count':g=g*w[ids,None]
                spec+=(abs(fwht(g))**2).sum(1)
            for d in range(n+1):
                J=ok & (D==d)
                W=wt if mode=='count' else np.ones_like(wt)
                truth=np.sum((K[J]**power)*W[J])/W[J].sum()
                pred=sum(a*kraw(n,d,b) for a,b in zip(spec,levels))*(2**n)*ch(n,d)/W[J].sum()
                assert abs(pred-truth)<1e-12
                if power==1:
                    i,j=np.where(J)
                    hist={}
                    for X,Y in zip(i,j):
                        a,b=words[X],words[Y]
                        key=(sum(a[n:]),sum(a[:n]*b[:n]),sum(a[:n]*(1-b[:n])))
                        hist[key]=hist.get(key,0.)+W[X,Y]/W[J].sum()
                    assert max(abs(hist[t,i,j]-p)for t,i,j,p in types(n,m,d,mode))<1e-12
    print('L=9, all 7 distances, both measures, powers 2 and 4: verified')

def reversal():
    n,m=8,6
    words=np.array(list(product((0,1),repeat=n+m)),np.int8)
    w=np.array([1/ch(m+n,int(j))for j in words.sum(1)])
    _,U,x=next(ensemble(3))
    z=states(U,x,words)
    P=(z[:,:,None]*z[:,None,:].conj()).reshape(len(z),-1)
    levels=[i.bit_count() for i in range(2**n)]
    def spec(g,w):
        h=fwht((g*w[:,None]).reshape(2**n,-1))
        return (abs(h)**2).sum(1)
    for kind,y in [('bits',np.ones_like(w)),('count',w)]:
        v=spec(P,y)
        b=spec(np.ones((len(z),1)),y)
        row=[]
        for d in (1,4):
            k=np.array([kraw(n,d,j) for j in levels])
            row.append((k@v)/(k@b))
        # Cross-check without the Walsh transform, directly over all xor masks.
        ids=np.arange(len(z))
        for d,val in zip((1,4),row):
            num=den=0.
            for pos in combinations(range(m,n+m),d):
                t=ids^sum(1<<i for i in pos)
                ww=y*y[t]
                q=abs((z.conj()*z[t]).sum(axis=1))**2
                num+=np.sum(ww*q)
                den+=np.sum(ww)
            assert abs(num/den-val)<2e-11
        assert (row[0]>row[1])==(kind=='bits')
        print('full L=15, D=9, m=6, d=1,4',kind,*['%.5f'%a for a in row])
    c=Fraction(1,16)
    co=[Fraction(1),c]
    for _ in range(3):co.append(2*c*co[-1]-co[-2])
    assert sum(co[abs(4-2*j)] for j in range(5))/5==Fraction(781,4096)
    print('limiting count cosine at d=4',(sum(co[abs(4-2*j)] for j in range(5))/5))
    for N in (14,99):
        for d in (1,4):
            den=num=0
            for i,j in product(range(N-d+1),range(d+1)):
                v=Fraction(ch(N-d,i)*ch(d,j),ch(N,i+j)*ch(N,i+d-j))
                num+=v*co[abs(d-2*j)]
                den+=v
            assert num/den==c if d==1 else num/den>c
            print('analytic model L',N+1,'d',d,'bits %.6f count %.6f'%((1+c**d)/2,(1+num/den)/2))

def long():
    # One fixed H for all trials. No fitting, resampling H or importance weights.
    B=4096
    rng=np.random.default_rng(20261226)
    print('D=18 L=100; mean |overlap|^2; B=4096 per entry')
    print('initial law m d=1 and d=floor(n/2), n=99-m')
    for mode,U,x in ensemble(6):
        for kind in ('bits','count'):
            for m in (0,8,32):
                row=[]
                for d in (1,(99-m)//2):
                    a,b=draw(99-m,m,d,kind,B,rng)
                    z=states(U,x,np.r_[a,b])
                    q=abs((z[:B].conj()*z[B:]).sum(1))**2
                    row.append('%.4f'%q.mean())
                print(mode,kind,m,*row)
if __name__=='__main__':
    small()
    reversal()
    long()
