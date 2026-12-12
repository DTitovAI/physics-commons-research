"""Finite inequalities for the strip-height and speed barriers. See branch.md.
Python 3, NumPy, python-flint. Run with assertions enabled.
"""
import numpy as np
from flint import arb, ctx
from functools import lru_cache

ctx.prec = 100
S = 2**22
R = 10000
I = np.int64

def down(x):
    return int(arb(x).lower().floor().unique_fmpz())

def up(x):
    return -down(-x)

def ends(xs, scale=R):
    lo = np.array([down(x*scale) for x in xs], dtype=I)
    hi = np.array([up(x*scale) for x in xs], dtype=I)
    return lo, hi

@lru_cache(None)
def levels():
    # Compare squared distances (in units S^-2) to exp(2k/R).
    u = [((arb(2)*k/R).exp()*(S*S)) for k in range(-10*R, R+1)]
    return ends(u, 1)

def table(ds, L, N):
    r0, r1 = ends([(-ds*i).exp() for i in range(L+1)], S)
    c0, c1 = ends([(arb.pi()*i/N).cos() for i in range(N+1)], S)
    r0 = np.maximum(0, r0[1:,None])
    r1 = np.minimum(S, r1[:-1,None])
    dl = (S-r1)**2 + 2*r0*np.maximum(0, S-c1[:-1])
    dh = (S-r0)**2 + 2*r1*(S-c0[1:])
    ll, lh = levels()
    assert ll[-1] > dh.max() and lh[0] <= dl[dl>0].min()
    # D >= ceil(exp(2k/R)*S^2) implies ell >= k/R.
    lo = np.searchsorted(lh, dl, side='right')-1-10*R
    hi = np.searchsorted(ll, dh, side='left')-10*R
    assert np.count_nonzero(dl==0)==1 and dl[0,0]==0
    # The radial average of -ell in this cell is <= 1-log(ds)+ds.
    lo[0,0] = -up((1-ds.log()+ds)*R)
    # Only a lower bound on k0 is used. Truncation also keeps products small.
    k = R//2+np.minimum(16*R, R*(S*S-r1*r1)//(2*dh[:,::-1]))
    assert np.max(np.abs(lo))<=11*R and np.max(np.abs(hi))<=11*R
    return lo,hi,k

def product(x, y):
    """Upper bound on x*y for a scalar Arb x and an array y of exact integers."""
    return np.maximum(down(x*R)*y, up(x*R)*y)

class Cells:
    def __init__(self,m,H,L,N,tab=None):
        self.ds = ds = arb(H)/L
        self.L,self.N = L,N
        assert 0 < ds < 1 and L <= 2400 and N <= 2400
        self.lo,self.hi,self.k = tab if tab is not None else table(ds,L,N)
        self.a = a = arb(2)/m
        self.il,self.iu = ends([ds*i for i in range(L+1)])
        wl,wu = ends([(-a*ds*i).exp() for i in range(L+1)])
        self.wl,self.wu = wl[1:,None],wu[:-1,None]
        self.grid = np.arange(N)
        self.vert = np.arange(L)

    def Q(self,k):
        return (1-(-self.a*self.ds*k).exp())/self.a

    def functional(self,B,T,u,v):
        # Upper enclosure of A(0,B*ds) - u*c0 - v*A(j*pi/N,T*ds).
        # u,v here are percentages. Return the j-independent part.
        D,E = 1/self.Q(B),arb(v)/100/self.Q(T)
        assert 0 <= u <= 100 and 0 <= v <= 100 and 0 < D < 1 and 0 <= E < 2
        C = D-E
        assert C > 0 or C < 0
        near = np.minimum(self.vert+1,B)
        far = np.minimum(self.vert,T)
        z0 = np.maximum(B-1-self.vert,self.vert-B)
        z1 = np.maximum(T-1-self.vert,self.vert-T)
        P = 2*(product(D,self.iu[near,None]-self.lo[z0,:])
               +product(-E,self.il[far,None])
               +product(C,(self.hi if C>0 else self.lo)[:,::-1])
               -u*(R//100)*self.k)
        # A negative log singularity with a negative multiplier has an
        # integral upper bound. Add headroom for arbitrary partial cells.
        for i in (B-1,B):
            if 0 <= i < self.L:
                P[i,0] = 2*R*R*60
        if C < 0:
            P[0,-1] = 2*R*R*60
        return P,product(E,self.hi[z1,:])

    def prefixes(self,fun,j):
        P,V = fun
        def fold(k):
            z = k % (2*self.N)
            return np.minimum(z,2*self.N-1-z)
        d = P+V[:,fold(self.grid+j)]+V[:,fold(self.grid-j)]
        # Each entry divided by R bounds the cell average. Ceil before sums.
        f = -np.floor_divide(-np.maximum(self.wl*d,self.wu*d), 2*R*R)
        return np.vstack((np.zeros(self.N,dtype=I),np.cumsum(f,axis=0)))

    def test(self,fun,p,q,T,rhs):
        # p <= N b(t)/pi <= q, where t=T*ds.
        a = self.prefixes(fun,q)
        if p==0 and rhs==0:
            # Every positive admissible prefix is negative, even within cell 1.
            return a[1:,:q].max(initial=-1)<0 and a[1:T+1,q:].max(initial=-1)<0
        hi = int(a[T:,:p].max(axis=0).sum()+a[:,p:q].max(axis=0).sum()
                 +a[:T+1,q:].max(axis=0).sum())
        return bool(hi*100 < down(arb(rhs)*R*self.N/self.ds))


def speed(m,H):
    # Enclose the Fourier integral over every prefix [0,b] and every height.
    a=arb(2)/m
    K,nh,nb=48,80,256
    angles=[arb.pi()*arb(2*j+1,1)/(2*nb) for j in range(nb)]
    sine=[[(b*n).sin()/arb.pi()/(n*n) for b in angles] for n in range(1,K+1)]
    prev=[(arb(1),arb(1)) for _ in range(K)]
    best=-1
    for i in range(1,nh+1):
        h=arb(H)*i/nh
        r=(-a*h).exp()
        q=(1-r)/a
        mean=1/a-h*r/(1-r)
        # Use the upper endpoint for b/pi in the nonnegative linear term.
        v=[mean*(j+1)/nb+2/(arb.pi()*K) for j in range(nb)]
        for n in range(1,K+1):
            e=(-n*h).exp()
            s=(1-e*r)/(n+a)/q
            t=(r-e)/(n-a)/q
            l,k=prev[n-1]
            prev[n-1]=(s,t)
            S=s.union(l)
            T=t.union(k)
            coeff=(T+S if n%2 else T-S)
            v=[x+coeff*y for x,y in zip(v,sine[n-1])]
        best=max(best,max(up(x*R) for x in v))
    assert 4*best < m*R,(m,best)
    print('speed',m,H,'bound in units 1/10000',best)

def verify():
    assert __debug__
    cuts3=[249,607,903,1053,1141,1197,1235,1263,1284,1300,1313,1324,1333,
           1341,1348,1355,1361,1367,1372,1377,1382,1387,1392,1397,1402,1407,
           1412,1418,1424,1431,1439,1448,1459,1473,1492,1520,1568,1760]
    g=Cells(3,'4.4',1760,1760)
    left=0
    for v,cut in [(66,cuts3[:1]),(98,cuts3[1:])]:
        form=g.functional(1760,660,100-v,v)
        for q in cut:
            assert left<q and g.test(form,left,q,660,0),(3,left,q)
            left=q
    assert left==1760
    print('height',3,'4.4 all cuts excluded')
    del g,form
    for m in range(4,12):
        N=400 if m==4 else 200
        H='2.8' if m==4 else '2.9'
        g=Cells(m,H,N,N)
        T=3*N//8
        p=0
        for v,ends_ in [(40, [49,81] if m==4 else [17,45]),
                        (86, [176,227,255,272,283,291,297,302,306,309,312,315,
                              318,321,324,327,330,334,339,346,357,394,400]
                         if m==4 else [94,122,138,150,160,171,198,200])]:
            fun=g.functional(N,T,100-v,v)
            for q in ends_:
                assert p<q and g.test(fun,p,q,T,0),(m,p,q)
                p=q
        assert p==N
        print('height',m,H,'all cuts excluded')
    for x,points in enumerate([[360],[328,360],[297,334,360],[282,311,360],
                               [272,300,321,360],[263,294,309,324,360]],23):
        L=x*16
        g=Cells(4,arb(x)/10,L,360)
        p=0
        for q in points:
            v=50 if p else 0
            assert p<q and g.test(g.functional(L-16,160,0,v),p,q,160,100-v)
            p=q
        assert p==360
        print('speed',4,'through',x,'tenths: all cuts excluded')
    for m,H in [(4,'2.2'),(5,'2.9'),(6,'2.9'),(7,'2.9'),(8,'2.9'),(9,'2.9'),(12,4)]:
        speed(m,H)

if __name__=='__main__':
    verify()
