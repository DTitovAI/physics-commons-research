"""Local checks for PC-3407. Run python3 -I verify.py, with NumPy and assertions."""
from math import exp, log, log1p, sqrt, tanh
from fractions import Fraction as F
import numpy as np

assert __debug__
def adj(x):return x.conj().T
def trnorm(x):return sum(abs(np.linalg.eigvalsh(x)))
def cm(x,y):return x@y-y@x
def dis(C,x):
    R=adj(C)@C
    return C@x@adj(C)-(R@x+x@R)/2
def trace(x):return float(np.trace(x).real)
def spectrum(x,y):
    L=np.linalg.cholesky(y)
    W=np.linalg.inv(L)
    r,U=np.linalg.eigh(W@x@adj(W))
    return r,adj(W)@U
def check_cones():
    rng=np.random.default_rng(3407)
    count=0
    for d in [2,3,4,7]:
        def rand():return rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        def state():
            x=rand()
            x=x@adj(x)+.06*np.eye(d)
            return x/trace(x)
        P=np.diag([1]+[0]*(d-1))
        Q=np.eye(d)-P
        g=.13/d
        alpha=1/d
        eta=alpha-g
        def drift(x,z):
            return np.eye(d)*trace(x)/d-x+g*cm(cm(P,z),x)
        for _ in range(150):
            x,y=state(),state()
            r,V=spectrum(x,y)
            a,b=r[0],r[-1]
            R=tanh(log(b/a)/4)
            assert trnorm(x-y)/2<=R+1e-10
            assert trnorm(drift(x,x)-drift(x,y))<=g*trnorm(x-y)+1e-10
            vals=[]
            for j in (0,-1):
                v=V[:,j];v=v/np.linalg.norm(v)
                assert np.linalg.norm(x@v-r[j]*(y@v))<1.e-10
                vals.append((v.conj()@(drift(x,x)-r[j]*drift(y,y))@v).real/(r[j]*(v.conj()@y@v).real))
            assert vals[1]-vals[0]<=-eta*(b+1/a-2)+1.e-9
            assert (1-R**2)*(vals[1]-vals[0])/4<=-eta*R*(1+R)+1.e-9
            C=rand()
            U=np.eye(d)+.07*C
            r2,_=spectrum(U@x@adj(U),U@y@adj(U))
            assert np.allclose(r,r2,rtol=2.e-10,atol=1.e-11)
            assert abs(trace(Q@drift(x,x))-(trace(Q)/d-trace(Q@x)-g*np.linalg.norm(cm(P,x))**2))<1e-10
            # First-order measurement term with compensator removed is a congruence tangent.
            E=adj(C)@C
            for j in (0,-1):
                z=x-r[j]*y; w=V[:,j]
                assert abs(w.conj()@(dis(C,z)-C@z@adj(C))@w)<1.e-8
            count+=1
    print('Contact, trace, congruence, leakage and compensator checks:',count)
    assert 2*F(1,20)+2*F(1,20)/F(9,20)==F(29,90)
    A=4*(1+1/9);J=29/90;T=2/.45*log(2*(1+2*A)/(1-J));q=(1+J)/2
    assert exp(-T/2)+2*A*exp(-.45*T/2)+J<=q and exp(-.45*T)+.25<=q
    print('Qubit (5) T %.9f q %.9f leakage <= 0.1'%(T,q))

def finite_instruments():
    # Evolve both record trees with the same discrete outcomes and an unobserved reset.
    rng=np.random.default_rng(150)
    x=np.array([[.4,.25j],[-.25j,.6]])
    z=np.array([[.82,-.26],[-.26,.18]],dtype=complex)
    P=np.diag([1.,0.])
    def feedback(w):
        h=1j*.11*cm(P,w/trace(w))
        a,b=np.linalg.eigh(h)
        return (b*np.exp(-1j*a))@adj(b)
    def before(X,U):return .68*(U@X@adj(U))+.32*trace(X)*np.eye(2)/2
    for level in [.5,.85,.997]:
        ops=[np.diag([sqrt(level),sqrt(1-level)]),np.diag([sqrt(1-level),sqrt(level)])]
        basis=np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
        ops=[basis@M@adj(basis) for M in ops]
        tree=[(x,z,x)]
        rhs=0.
        for _ in range(8):
            buf=[]
            for u,v,w in tree:
                A,B=feedback(u),feedback(v)
                rhs+=trnorm(before(u,A)-before(u,B))
                for m in ops:
                    buf.append(tuple(m@a@adj(m) for a in (before(u,A),before(v,B),before(w,B))))
            tree=buf
            assert max(abs(sum(trace(t[j]) for t in tree)-1) for j in range(3))<1.e-10
            assert sum(trnorm(u-w) for u,v,w in tree)<=rhs+1.e-11
            assert sum(trnorm(w-v) for u,v,w in tree)<=trnorm(x-z)+1.e-10
    print('Discrete instrument consistency: 3 controls of measurement strength, 8 layers')

def integral(y,dx):
    return (sum(y[1:-1])+(.5*y[0]+.5*y[-1]))*dx
def stationary(a,b,k,D,n):
    B=b+k
    w=log(90*(1+D/min(a,B))+90*max(a,B)/min(a,B))
    t=np.linspace(-w,w,n+1)
    u=np.exp(t);x=u/(1+u)
    G=-(a/u+B*u)+(a-b)*t
    dens=np.exp((G-G.max())/D)*(u+2+1/u)
    def E(f):return integral(f*dens,2*w/n)/integral(dens,2*w/n)
    assert abs(E((a+b)*x+k*x*x)-a)<3.e-10
    assert abs(E(2*x*(a-(a+b)*x-k*x*x)+2*D/(u+2+1/u)**2))<5.e-10
    return E(x)
def passage(a,b,k,D,c,reverse,n):
    p=a if not reverse else b+k
    r=b+k if not reverse else a
    M=a+b+2*k
    v0=p/(180*D)
    assert v0<p/M
    z0,z1=log(v0/(1-v0)),log(c/(1-c))
    z=np.linspace(z0,z1,n+1);dz=(z1-z0)/n
    u=np.exp(z)
    fac=u+2+1/u
    g=(-p/u-r*u+(b-a if reverse else a-b)*z)/D
    s=np.exp(g)*fac/D
    inner=np.r_[0.,np.cumsum((s[1:]+s[:-1])*(dz/2))]+exp(g[0])/p
    v=v0/p+integral(inner*np.exp(-g)/fac,dz)
    # The omitted initial piece and normalized initial kernel lie between
    # the constant-drift bounds 1/p and 1/(p-M*v0).
    err=(v0+integral(np.exp(g[0]-g)/fac,dz))*(1/(p-M*v0)-1/p)
    U=c/(1-c)**2/D;V=p/D*(1+log1p(c*D/p)/(1-c)**2)
    assert M*V<p
    high=(c+M*U)/(p-M*V)
    assert c/p<=v<=v+err<=high
    return v,high
def laplace(rev,D,n,rate):
    # Independent positive jump approximation on a graded population grid.
    # For (a,b,K)=(1,1,4) evaluate E exp(-rate*tau) by forward ratios.
    p,c,M=(5 if rev else 1),.5,10.
    pts=np.expm1(np.linspace(0,log1p(D*c/p),n+1))*p/D
    step=np.diff(pts)
    diff=0.;logprod=0.
    for j,x in enumerate(pts[:-1]):
        h=(10*x-4*x*x) if rev else (2*x+4*x*x)
        right=step[j];left=step[j-1] if j else right
        d=2*D*(x*(1-x))**2/(right+left)
        up=(d+max(p-h,0))/right
        down=(d+max(h-p,0))/left
        diff=(rate+down*diff/(1+diff))/up
        logprod+=log1p(diff)
    value=exp(-logprod)
    U=c/(1-c)**2/D;V=p/D*(1+log1p(c*D/p)/(1-c)**2)
    assert M*V<p
    hi=(c+M*U)/(p-M*V)
    gap=p/(p+rate*c)-value
    bound=rate*(M+rate)/(p+rate*c)*(U+V*hi)
    assert 0<gap<bound
    return value

def run():
    check_cones()
    finite_instruments()
    for a,b,k in [(1,1,0),(1,1,4),(1,.2,3),(.3,3,1),(2,.5,0)]:
        ds=[.05,.2,1,5,25,100,1000,1.e5,1.e8]
        means=[stationary(a,b,k,d,8192) for d in ds]
        assert max(abs(m-stationary(a,b,k,d,4096)) for m,d in zip(means,ds))<1e-10
        if k:
            B=b+k
            assert all(v>w for v,w in zip(means,means[1:]))
            assert means[0]<2*a/(sqrt((a+b)**2+4*k*a)+a+b) and means[-1]>a/(a+B)
            prefactor=2*k*a*B/(a+B)**2
            scaled=[(m-a/(a+B))*d/log(d/sqrt(a*B))/prefactor for m,d in zip(means[-3:],ds[-3:])]
            assert abs(scaled[-1]-1)<.05 and abs(scaled[-1]-1)<abs(scaled[0]-1)
        else:assert all(abs(m-a/(a+b))<2e-12 for m in means)
        if (a,b)==(1,1):
            print('a=b=1 K=%d'%k, 'D=0.05,1,100,100000:',*[round(means[j],9) for j in (0,2,5,7)])
    for rev in [False,True]:
        for D in (1000,10000,100000):
            vals=[passage(1,1,4,D,.5,rev,2**p) for p in (14,15,16)]
            v,h=vals[-1]
            assert abs(vals[-2][0]-v)<1.e-6
            print('From',int(rev),'D',D,'toward 1/2: numerical %.8f upper %.8f'%(v,h))
            for rate in (.5,3.,10.):
                vs=[laplace(rev,D,n,rate) for n in (8192,16384,32768)]
                assert abs(vs[-1]-vs[-2])<2.e-5
                if rate==3:print('  Laplace at 3: %.8f'%vs[-1])
    print('PASS')
if __name__=='__main__':run()
