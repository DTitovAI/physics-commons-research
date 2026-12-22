"""Finite falsification tests for the charge-winding construction. Python 3 + NumPy."""
from collections import Counter, defaultdict
from itertools import product, combinations
from math import comb
import numpy as np

def code(w):
    s = '0'+w+'0'
    positions = [-1]+[j for j in range(len(s)-1) if s[j]==s[j+1]]+[len(s)-1]
    t = ''
    for i,j in zip(positions,positions[1:]):
        t += 'v'*((j-i-1)//2)
        if j!=len(s)-1:
            t += s[j]
    return t

def height(w):
    s=b=0
    for c in w+'0':
        s+=1 if c=='1' else -1
        b=min(b,s)
    return b

def occ(w,u):
    return sum(w.startswith(u,i) for i in range(len(w)))

base=[('100101','101001'),('1000101','1010001')]
melt=[(u+'1100',u+'1010') for u in map(''.join, product('01',repeat=3))
      if u not in ('010','101')]
moves=[]
for x,y in ('01','10'):
    def bit(s):
        return s.replace('x',x).replace('y',y)
    for u,v,r,e in [('xyxx','xxyx',1,1),('xyxxx','xxxyx',2,1),
                    ('xyxxyy','xxyyxy',2,1),('xyxyxx','xxyxyx',2,-1)]:
        moves.append((bit(u),bit(v),r,e))

def apply(w,u,v):
    p=len(u)
    s='0'*p+w+'0'*p
    for j in range(len(s)-p+1):
        if s.startswith(u,j):
            t=s[:j]+v+s[j+p:]
            if '1' not in t[:p]+t[-p:]:
                yield t[p:-p]

def jump(t,r):
    for j in range(len(t)-r):
        if t[j]=='v' and t[j+r]!='v':
            sign=(-1)**t[j+1:j+r].count('v')
            block = t[j+1:j+r+1].replace('v','').ljust(r,'v')
            yield (t[:j]+block+'v'+t[j+r+1:],r,sign)

def local(L):
    sectors=defaultdict(set)
    seen={}
    isolated=[]
    count=frozen=0
    for bits in product('01',repeat=L):
        w=''.join(bits)
        t=code(w)
        q=t.replace('v','')
        H=t.count('v')
        tag=(q,H)
        assert t not in sectors[tag]
        sectors[tag].add(t)
        s='000'+w+'000'
        assert (occ(s,'1101'),occ(s,'1011'),occ(s,'0010')+occ(s,'1101')) == (
            occ(t,'1v'),occ(t,'v1'),sum(bool(g) for g in t.replace('0','1').split('1')))
        assert (not H)==('010' not in s and '101' not in s)
        actual=Counter()
        for u,v,r,e in moves:
            for z in apply(w,u,v):
                assert height(w)==height(z)
                actual[(code(z),r,e)]+=1
                count+=1
        assert actual==Counter(pair for r in (1,2) for pair in jump(t,r)),(w,t,actual)
        for u,v in base:
            for z in apply(w,u,v):
                assert height(w)==height(z) and code(z).replace('v','')==q
        melted=0
        for u,v in melt:
            for z in apply(w,u,v):
                assert height(w)==height(z)
                if H==0:
                    assert 'v' in code(z) and z not in seen and occ(z+'0','1010')==1
                    seen[z]=w
                    melted+=1
        if H==0:
            frozen+=1
            if not melted:
                isolated.append(w)
    assert all(len(words)==comb(len(q)+h,h) for (q,h),words in sectors.items())
    assert all(w==''.join(sorted(w)) for w in isolated)
    return 2**L,count,frozen,len(seen)

def doublets(d):
    n=d+2
    z=np.exp(2j*np.pi*np.arange(n)/n)
    V=z[None,:]**np.arange(n)[:,None]/np.sqrt(n)
    for r in range(d-1):
        roots=[0,1,2,3+r]
        f=np.prod([np.sin(np.pi*(np.arange(n)-a)/n) for a in roots],axis=0)
        assert sum(f < -1e-12)==r
        C=(V*f) @ V.conj().T
        T=C[2:,2:]
        assert max((abs(T[i,j]) for i in range(d) for j in range(d) if abs(i-j)>2),default=0)<1e-12
        u,P=np.linalg.eigh(T)
        assert (sum(u < -1e-9),sum(abs(u)<1e-9))==(r,2)
        B=P[:,r:r+2]
        X=np.diag(np.ones(d-1),1)
        traceless=[]
        for R in (X+X.T,1j*(X-X.T),X @ X+(X @ X).T,1j*(X @ X-(X @ X).T)):
            Q=B.conj().T @ R @ B
            traceless.append([Q[0,0].real-Q[1,1].real,Q[0,1].real,Q[0,1].imag])
        assert np.linalg.matrix_rank(traceless,tol=1e-9)==2
        if not r:
            assert all(abs(u[j]-u[j-1])>1e-10 for j in range(2,d))
    return d-1

def ring(L):
    N=(L-1)//2
    a=L-2*N
    low=[]
    for subset in combinations(range(L),N):
        w=''.join('1' if j in subset else '0' for j in range(L))
        s=w+w
        f=sum(s.startswith(('11','100'),j) for j in range(L))
        assert f>=1
        row=0
        kinds=[]
        for b,(u,v) in enumerate(base,1):
            for U,V,h in [(u,v,-b),(v,u,b)]:
                for j in range(L):
                    if not s.startswith(U,j):
                        continue
                    Z=list(w)
                    for k,c in enumerate(V):
                        Z[(j+k)%L]=c
                    t=''.join(Z)*2
                    assert sum(t.startswith(('11','100'),i) for i in range(L))==f
                    row+=2.0**(-h)
                    kinds.append(h)
                    if f==1 and h>0:
                        start=next(k for k in range(L) if s.startswith('0'*(a+1),k))
                        assert t.startswith('0'*(a+1),(start-2)%L)
        assert row<=4.25*f
        if f==1:
            assert sorted(kinds)==[-a,a]
            low.append(w)
    assert len(low)==L
    return comb(L,N),len(low)

if __name__=='__main__':
    print('local: words, forward transfers, frozen, frozen wall images')
    print('L=1..14, all counts',tuple(map(sum,zip(*(local(L) for L in range(1,15))))))
    print('Toeplitz: prescribed adjacent doublets and rank-two splitting, d=2..40',
          sum(doublets(d) for d in range(2,41)))
    print('ring: L=8..17, sectors summed and low configurations',
          tuple(map(sum,zip(*(ring(L) for L in range(8,18))))))
