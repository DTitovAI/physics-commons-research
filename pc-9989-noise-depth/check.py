"""Exact local algebra, square-lattice routing and small-circuit tests. Python 3.9+."""
from fractions import Fraction as F

from math import log, exp

def routing(L, trace=False):
    assert L & (L-1) == 0
    active = {(0,0)}
    hits, depth, layers = 1, 1, []
    s = L
    while s >= 2:
        roots = {(i,j) for i in range(0,2*L,2*s) for j in range(0,L,s)}
        assert active == roots
        for axis, dist in [(0,s),(1,s//2)]:
            origins = sorted(active)
            def shift(point,k):
                x,y = point
                return (x+k,y) if axis == 0 else (x,y+k)
            for k in range(dist):
                gates = [(shift(o,k),shift(o,k+1)) for o in origins]
                assert len(set(z for g in gates for z in g)) == 2*len(gates)
                for u,v in gates:
                    assert u in active and v not in active
                    assert sum(abs(a-b) for a,b in zip(u,v)) == 1
                    assert 0 <= v[0] < 2*L and 0 <= v[1] < L
                    if k:
                        active.remove(u)
                    active.add(v)
                if trace:
                    layers.append(('SWAP' if k else 'CNOT',gates))
                depth += 1
                hits += len(active)
        s //= 2
    assert active == {(i,j) for i in range(0,2*L,2) for j in range(L)}
    assert depth+1 == 3*L-1 and hits == 1 + 4*(L*L-L)
    return hits,depth+1,layers

def trans(M):
    return list(zip(*M))

def mul(A,B):
    return [[sum(a*b for a,b in zip(r,c)) for c in trans(B)] for r in A]

def gamma(M):
    return [[M[(i&2)|(j&1)][(j&2)|(i&1)] for j in range(4)] for i in range(4)]

def noise(M,a):
    # Apply a replacement by the normalized identity times the partial trace.
    for b in (1,2):
        M = [[a*M[i][j] + ((1-a)*(M[i][j]+M[i^b][j^b])/2 if (i^j)&b==0 else 0)
              for j in range(4)] for i in range(4)]
    return M

def diag(l):
    return [[x*int(i==j) for j in range(4)] for i,x in enumerate(l)]

def algebra(a):
    # The four columns are unnormalized decoder eigenstates in input order.
    V = [[1,0,0,0],[0,1,0,1],[0,1,0,-1],[0,0,1,0]]
    assert mul(trans(V),V) == diag([1,2,1,2])
    H = mul(mul(V,diag([1,F(1,2),-1,F(-1,2)])),trans(V))
    assert mul(H,H) == diag([1]*4)
    Ha = noise(H,a)
    assert Ha == [[a,0,0,0],[0,0,a*a,0],[0,a*a,0,0],[0,0,0,-a]]
    T = gamma(Ha)
    assert T == [[a,0,0,a*a],[0,0,0,0],[0,0,0,0],[a*a,0,0,-a]]
    assert mul(T,T) == diag([a*a+a**4,0,0,a*a+a**4])
    # Basis of all real symmetric matrices supported on 00,11.
    for entries in [[(0,0)],[(3,3)],[(0,3),(3,0)]]:
        Q = diag([0]*4)
        for i,j in entries:
            Q[i][j] = 1
        R = mul(mul(trans(V),noise(gamma(Q),a)),V)
        assert R == diag([R[i][i] for i in range(4)])

def small(a):
    L=2
    W,_,layers = routing(L,True)
    n = 2*L*L
    def bit(pt):
        return 1 << (pt[0]+2*L*pt[1])
    # Uniform diagonals on all helpers, zero on root. Use integer weights.
    N = 1 << n
    q = [int(not(x&1)) for x in range(N)]
    def errors(q):
        for k in range(n):
            q = [(a.denominator+a.numerator)*q[i]+(a.denominator-a.numerator)*q[i^(1<<k)]
                 for i in range(N)]
        return q
    q = errors(q)
    for kind,layer in layers:
        t = [0]*N
        for i,w in enumerate(q):
            j=i
            for u,v in layer:
                if kind=='CNOT':
                    if j&bit(v):
                        j ^= bit(u)
                elif bool(j&bit(v)) != bool(j&bit(u)):
                    j ^= bit(u)|bit(v)
            t[j] += w
        q = errors(t)
    for i,w in enumerate(q):
        k = sum(bool(i & (1<<b)) for b in range(0,n,2))
        assert F(w*N,sum(q)) == 1+(-1)**k*a**W

def line(a,d):
    m = d//2
    H = log(2*m+1)/2  # rigorous lower bound before rounding
    qinv = a**(2*(d-m))/(1+a**(2*(d-m)))
    h = 3*exp(2+(2*d+1)*qinv*log(2)+log(a)*H/3)
    gap_sum = a**(1/18)/(1-a**(1/18))
    return h*gap_sum, log(a)*m/3+log(4*d+1)+log(h)-2*log(1-h*gap_sum) if h*gap_sum<1 else None

def main():
    a = F(47,50)
    z = a**10*(1+a*a)
    assert z>1 and F(93,100)**10*(1+F(93,100)**2)<1
    print('p=3/50, squared bulk factor',z)
    assert a*z**8>1 and (a*z**8)**256>2
    print('a*z^8 > 1, depth K/16 witness margin at L=64 checked exactly')
    for d0 in range(2,201):
        for g in range(1,2*d0+1):
            assert 6*min(d0//2,(g+1)//2)>=g
    e=F(4,5)
    assert 2*e**2>1 and e**4*(1+e*e)<1
    print('omitting final noise gives false NPT signal at p=1/5, L=1')
    for x in [F(0),F(1),F(1,3),F(1,2),a]:
        algebra(x)
        small(x)
    print('local decoder and witness, all 256 pre-decoder probabilities at L=2: 5 rational cases passed')
    for j in range(8):
        L = 2**j
        W,d,_ = routing(L)
        if L>=64:
            K=L*L
            pad=K//16-d
            assert pad>=0 and W+pad-4*K==K//16-7*L+2
            assert a**(2*(W+pad))*(a*a+a**4)**K>=4
        for t in range(3*L):
            assert W+t<4*L*L and d+t<3*(2*L)-1
        print('L, depth, pre-decoder hits:',L,d,W)
    # A floating point sanity check only, not a uniform bound or part of the proof.
    b,c=line(.35,10**20)
    assert b<1 and c<0
    print('1D sample at a=.35, d=10^20: hG=%.6f log-ratio=%.2f'%(b,c))

def dense_test():
    # Optional independent density-matrix calculation, qubits ordered by rows.
    import numpy as np
    a=47/50
    def kron(blocks):
        return reduce(np.kron,blocks)
    def act(R,B,ids):
        axes=list(ids)+[i for i in range(8) if i not in ids]
        perm=axes+[x+8 for x in axes]
        n=len(B)
        x=R.reshape((2,)*16).transpose(perm).reshape(n,256//n,n,256//n)
        y=np.einsum('ia,apbq,jb->ipjq',B,x,B,optimize=True)
        return y.reshape((2,)*16).transpose(np.argsort(perm)).reshape(256,256)
    def channel(R):
        for i in range(8):
            x=R.reshape((2,)*16).swapaxes(0,i).swapaxes(8,8+i).reshape(2,128,2,128)
            replacement=np.kron(np.eye(2)/2,x[0,:,0,:]+x[1,:,1,:])
            y=replacement.reshape((2,)*16).swapaxes(0,i).swapaxes(8,8+i)
            R=a*R+(1-a)*y.reshape(256,256)
        return R
    C=np.eye(4)[[0,1,3,2]]
    S=np.eye(4)[[0,2,1,3]]
    U=np.array([[1.,0,0,0],[0,1,0,1],[0,1,0,-1],[0,0,1,0]])
    U[:,[1,3]]/=np.sqrt(2)
    root=np.diag([1.,0.])
    T=np.array([[a,a*a],[a*a,-a]])
    eig,V=np.linalg.eigh(T)
    qm,qp=[np.outer(v,v) for v in V.T]
    def witness(P):
        x=np.zeros((4,4))
        x[0,0],x[1,2],x[2,1],x[3,3]=P.ravel()
        return x
    Fop=kron([witness(qm)]+[witness(qp)]*3)
    for unitary in (False,True):
        helper=np.ones((2,2))/2 if unitary else np.eye(2)/2
        R=channel(kron([root]+[helper]*7))
        R=channel(act(R,C,[1,0]))
        R=channel(act(R,S,[1,2]))
        R=channel(act(act(R,C,[4,0]),C,[6,2]))
        for pos in range(0,8,2):
            R=act(R,U,[pos,pos+1])
        R=channel(R)
        assert abs(np.trace(R)-1)<1e-12 and np.linalg.eigvalsh(R)[0]>=-1e-12
        axes=[i+8 if (i<8 and i%2) else i-8 if (i>=8 and i%2) else i for i in range(16)]
        pt=R.reshape((2,)*16).transpose(axes).reshape(256,256)
        mineig=np.linalg.eigvalsh(pt)[0]
        measured=np.sum(Fop*R.T)
        assert abs(measured-(1-a**9*(a*a+a**4)**2)/256)<1e-12
        assert mineig<=measured+1e-12 and measured<0
        if not unitary:
            assert abs(mineig-measured)<1e-12
        print('L=2, unitary gates',unitary,'witness %.12f min PT %.12f'%(measured,mineig))

if __name__=='__main__':
    import sys
    from functools import reduce
    if '--dense' in sys.argv:
        dense_test()
    else:
        main()
