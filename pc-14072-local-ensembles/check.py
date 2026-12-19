"""Small checks. Python 3.10+, NumPy. No external files."""
import math,itertools,collections
from fractions import Fraction as F
import numpy as np

def words(k):
    return itertools.product((-1,1),repeat=k)
def dist(i,j,L):
    return min((i-j)%L,(j-i)%L)
def weight(w):
    return math.prod(F(2+x,4) for x in w)
def exact_zero_field():
    # L=7, alpha=1/2. Store energies by their three independent
    # distance coefficients (1, 1/sqrt(2), 1/sqrt(3)) before scaling.
    L=7;k=3
    def energy(w):
        return tuple(-sum(w[i]*w[(i+d)%L] for i in range(L)) for d in (1,2,3))
    pairs=0
    off=0
    for a,b in itertools.product(words(k),repeat=2):
        direct=collections.Counter()
        gap=collections.Counter()
        for x in words(L-k):
            diff=tuple(i-j for i,j in zip(energy(a+x),energy(b+x)))
            f=[]
            for d in (1,2,3):
                q=-sum(a[i]*a[j]-b[i]*b[j] for i in range(k) for j in range(i) if dist(i,j,L)==d)
                q-=sum((a[i]-b[i])*s for i in range(k) for j,s in enumerate(x,k) if dist(i,j,L)==d)
                f.append(q)
            direct[diff]+=weight(x)
            gap[tuple(f)]+=weight(x)
        assert direct==gap and sum(gap.values())==1
        if a!=b and gap[(0,0,0)]>0:off+=1
        pairs+=1
    assert off>0
    print('L=7 exact signed distance sectors, entries',pairs,'off-diagonal resonances',off)

def regression():
    # Periodic translation-invariant correlated law. Verify predictors
    # and the telescoping identity in rational arithmetic.
    L=32
    seq=tuple(1 if (n*n+3*n+1)%17<8 else -1 for n in range(L))
    w=[seq[i:]+seq[:i] for i in range(L)]
    def avg(v):return sum(v,F(0))/L
    for n in range(2,16):
        q=avg([sum(x[:n])**2 for x in w])
        c=avg([sum(x[:n])*x[n] for x in w])
        assert avg([sum(x[:n+1])**2 for x in w])-q==1+2*c
    for lag in range(1,6):
        d=[]
        for i in range(16):
            keys=[x[:max(0,i-lag+1)] for x in w]
            d.append([x[i]-F(sum(y[i] for y,b in zip(w,keys) if b==a),keys.count(a)) for x,a in zip(w,keys)])
            for j in range(i-lag+1):
                assert sum(a*b for a,b in zip(d[i],d[j]))==0
    print('14 telescoping identities and all separated residual pairs at lags 1..5 passed')

def tensor(v,L):
    t=np.ones((1,1))
    for i in range(L):t=np.kron(t,v)
    return t

def finite(L):
    # X basis, J=1. Compare parity-projected observables and exact product data.
    a=0.45;c=0.6
    w=np.array([0.]+[dist(0,j,L)**(-.5) for j in range(1,L)])
    w/=w.sum()
    v=np.array(list(words(L)),float)
    con=sum(w[d]*np.sum(v*np.roll(v,d,axis=1),axis=1) for d in range(1,L))
    H=np.diag(-.5*con)
    ids=np.arange(2**L)
    for j in range(L):H[ids,ids ^ (1<<j)]-=c
    assert np.max(np.abs(H-H[::-1,::-1]))<1e-12
    init=tensor(np.array([[1-a,c],[c,1+a]])/2,L)
    e=-a*a/2-c*c
    assert abs(np.trace(H @ init)/L-e)<1e-12
    d=2**(L-1)
    blocks=[H[:d,:d]+s*H[:d,::-1][:,:d] for s in (-1,1)]
    b0,b1=map(np.linalg.eigvalsh,blocks)
    gap=np.min(abs(b0[:,None]-b1[None,:]))
    assert gap>1e-9
    E,V=np.linalg.eigh(H)
    fi=V.T @ init @ V
    same=abs(E[:,None]-E[None,:])<1e-10
    D=V @ (fi*same) @ V.T
    assert np.linalg.norm(D[::-1,::-1]-D)<1e-8
    assert abs(np.dot(v[:,0],D.diagonal()))<1e-8
    assert abs(np.trace(H @ D)/L-e)<1e-10
    # finite canonical comparison
    lo=0.;hi=100.
    for i in range(80):
        beta=(lo+hi)/2
        p=np.exp(-beta*(E-E[0]));p/=p.sum()
        if p @ E/L>e:lo=beta
        else:hi=beta
    assert abs(p @ E/L-e)<1e-10
    G=(V*p) @ V.T
    xx=v[:,0]*v[:,1]
    print('L=%d  X_avg=0 within tolerance  XX_avg=%.7f  XX_Gibbs=%.7f'%(L,xx @ D.diagonal(),xx @ G.diagonal()))
def clocks():
    # The time average of a squared amplitude differs from a squared time average.
    # Compare exact integration of a gap pair with the integrated product at L=9.
    L=9
    a=.5
    for alpha in (.25,.5,.75):
        for delta in [(2,),(2,-2),(2,-2,-2,2)]:
            k=len(delta)
            b=np.array([sum(delta[i]*dist(i,j,L)**(-alpha) for i in range(k))
                        for j in range(k,L)])
            base=np.array(list(words(L-k)),float)
            probs=np.prod((1+a*base)/2,axis=1)
            values=base @ b
            assert abs(probs @ (values-probs @ values)**2-(1-a*a)*(b @ b))<1e-10
            time=2.3
            exact=probs @ np.sinc((values[:,None]-values[None,:])*time/np.pi) @ probs
            x,w=np.polynomial.legendre.leggauss(96)
            prod=np.prod(1-(1-a*a)*np.sin(time*(1+x[:,None])*b/2)**2,axis=1)
            assert abs(prod @ w/2-exact)<1e-11
        # Unscaled field variance for a single-site flip and a swap.
        for L1 in (257,1025,4097,16385):
            H=sum(dist(0,j,L1)**(-2*alpha) for j in range(1,L1))
            swap=sum((dist(0,j,L1)**(-alpha)-dist(1,j,L1)**(-alpha))**2
                     for j in range(2,L1))
            assert 2*(1-2**(-alpha))**2<=swap<=2
        print('alpha',alpha,'L=16385 single sum %.6f swap sum %.6f'%(H,swap))
    print('9 gap-pair integrals agree with product integrals')
if __name__=='__main__':
    assert __debug__
    exact_zero_field()
    regression()
    clocks()
    for L in [5,6,7,8]:finite(L)
    print('Finite diagnostics only. Limiting XX for the tilted example = 0.2025.')

