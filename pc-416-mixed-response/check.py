"""Deterministic finite diagnostics. Python 3 with NumPy, assertions enabled."""
import math
import itertools
import numpy as np
assert __debug__

def eq(x,y,tol=1e-9):
    assert np.max(abs(np.asarray(x)-np.asarray(y)))<tol

# Exact generator of (physical state, five-state controller).
# We use row probabilities and uniformize the tilted chain at a fixed rate.
# The parameter rescales every rate, so the derivative at time 1 is also a
# time derivative. Its value is the generator applied to the propagated row.
def compute(A,p,eps,d):
    c=A/p-2*eps*(1-p)
    assert c>0 and 0<=d<1
    states=list(itertools.product(range(3),range(5)))
    J=np.zeros((15,15,3))
    for i,(s,h) in enumerate(states):
        def add(t,u,rate,gain):
            j=states.index((t,u))
            J[i,j]+=rate*np.array([1,gain,gain*gain])
            J[i,i,0]-=rate
        if s==2:
            for t in [0,1]:
                add(t,0,eps*p/2,0)
        else:
            add(2,0,eps*(1-p),0)
            # two pairs, each plus starts at its own named source
            for k in [0,1]:
                plus=(s==k)
                orient=1 if plus else -1
                if h==0:
                    reward=0
                    u=1+1-s
                else:
                    guessed=(h-1)%2
                    reward=(2-c if h<=2 else 1)*(1 if guessed==k else -1)*orient
                    u=3+1-s
                add(1-s,u,c*(1+d*orient)/2,reward)
    init=np.zeros((3,15))
    init[0,[0,5,10]]=[p/2,p/2,1-p]
    G,B,C=J.transpose(2,0,1)
    def derivative(f):
        z,x,y=f
        return np.stack([z @ G,x @ G+z @ B,y @ G+2*x @ B+z @ C])
    lam=c+eps
    u=init
    w=math.exp(-lam)
    total=u*w
    for m in range(1,450):
        w*=lam/m
        u=u+derivative(u)/lam
        total+=w*u
    eq(total[0].reshape(3,5).sum(1),[p/2,p/2,1-p])
    mean=total[1].sum()
    var=total[2].sum()-mean**2
    der=derivative(total)[1].sum()
    eq(p*c+2*p*(1-p)*eps,A)
    if eps==0:
        removed=math.exp(-c)*(c*c+c*(1-c)**2)
        eq(der,p*(c-removed))
        eq(mean,p*c*c*math.exp(-c))
        eq(var,der-mean**2)
    assert 0<der*der/var<=A+1e-10
    return der*der/var

for regime in ('off','fixed','vanishing'):
    for c in (3,8,20,50):
        eps={"off":0,"fixed":.001,"vanishing":1/(100*c*c)}[regime]
        h=compute(1,1/c,eps,0)
        eq(h,compute(1,1/c,eps,.7))
        if c>=20 and regime!="fixed":assert h>.999
        if c==50 and regime=="fixed":assert .96<h<.98
        print('reversible A=1  p=1/%d  bridge=%.8f  precision=%.9f'%(c,eps,h))
# Test every label and every possible controller state for antisymmetry.
for guessed,k,cost in itertools.product([0,1],[0,1],[-48,0,1]):
    signs=[(1 if guessed==k else -1)*cost*s for s in [1,-1]]
    assert sum(signs)==0
# Odd sign current at positive entropy: full moments of the biased Poisson walk.
for c in (5,20,100):
    p=1/c
    d=.6
    EY=p*d*c
    EY2=p*((1-d*d)*c*(c+1)+d*d*(c**3+5*c*c+c))
    R=p*d*c*(1+c)
    vals=np.zeros(3)
    w=math.exp(-c)
    for k in range(450):
        vals+=p*w*np.array([(k-c)*k*d,(k-c)**2*(k*(1-d*d)+(k*d)**2),(k-c)**2*k*d])
        w*=c/(1+k)
    eq(vals,[EY,EY2,R],1e-6)
    print('odd ring c=%d  precision %.8f'%(c,R*R/(EY2-EY**2)))
# Independent integration of orientation in a cyclic three-site rotation.
P=np.roll(np.eye(3),1,axis=0)
e,V=np.linalg.eigh(1j*(P-P.T))
x,w=np.polynomial.legendre.leggauss(200)
mean=0.
for xx,ww in zip(x,w):
    t=20*(xx+1)
    prob=abs((V*np.exp(-1j*t*e)) @ V.conj().T)**2
    mean+=20*ww*math.exp(-t)*(prob[1,0]-prob[2,0])
eq(mean,3/13)
print('zero-entropy orientation %.9f'%(mean,))
def orient(seq):
    return sum([0,1,-1][(b-a)%3] for a,b in zip(seq,seq[1:]))
for marks in itertools.product(range(3),repeat=6):
    assert orient(marks)==-orient(marks[::-1])
# Verify the rank-one formula by optimizing odd currents as a finite matrix.
q=np.array([.17,.01,.28,.12,.18,.24])
ell=np.array([1.,2.,-1.,3.,-3.,2.])
ell-=q @ ell
rev=np.arange(5,-1,-1)
D=(np.eye(6)-np.eye(6)[rev])[:3].T
x=D.T @ (q*ell)
V=D.T @ (np.diag(q)-np.outer(q,q)) @ D
v=x @ np.linalg.solve(V,x)
m=(q+q[rev])/2
a=(q-q[rev])/(2*m)
b=(q*ell-(q*ell)[rev])/(2*m)
eq(v,m @ (b*b)+(m @ (a*b))**2/(1-m @ (a*a)))
print('odd score optimization passed')
# Homodyne shot noise with a weak reversible bridge, equal slopes and zero entropy.
for e in [.1,.01,.0001]:
    z=1-2*e
    val=1-2*e*e*(1-e)
    # Var(int_0^1 Z_t dt) from exponential autocorrelation
    f=2*(e+math.expm1(-e))/e**2
    prec=(z*val)**2/(val+4*val**2*(1-z*z)*f)
    assert prec<1 and (e>.0001 or prec>.99)
    print('homodyne p=%.4f  precision %.8f'%(e,prec))
# Mixed perturbations. Check the entropy allocation inequality, then recover the
# optimized precision from independent positive and negative Poisson counts.
def inv(s):
    if s==0:return 0.
    low,high=0.,1.
    for _ in range(51):
        x=(low+high)/2
        if 2*x*math.atanh(x)<s: low=x
        else:high=x
    return (low+high)/2
def f(s,z):
    return (z+(1-z)*inv(s))**2
rng=np.random.default_rng(416)
for D in [.3,.75,1]:
    for _ in range(80):
        weight=rng.dirichlet([1]*7)
        d=D*rng.random(7)
        t=rng.random(7)*2
        L=weight @ d/D
        q=weight*d/D
        s1=q @ t/L
        s0=(weight-q) @ t/(1-L)
        val=sum(w*f(a,b) for w,a,b in zip(weight,t,d))
        assert val <= (1-L)*f(s0,0)+L*f(s1,D)+1e-12
    L=.4
    def obj(x):
        return (1-L)*f((.5-x)/(1-L),0)+L*f(x/L,D)
    grid=np.linspace(0,.5,801)
    x=max(grid,key=obj)
    var=0.
    R=0.
    for W,S,J in [(1-L,.5-x,0),(L,x,D)]:
        z=inv(S/W)
        u,v=W*(1+z)/2,W*(1-z)/2
        eq((u-v)*math.log(u/v),S)
        gain=J+(1-J)*z
        var+=gain**2*(u+v)
        R+=gain*(u-(1-2*J)*v)
    eq(R**2/var,obj(x))
    assert obj(x)>=f(.5,L*D)-1e-10
    if D==1:eq(x,0.)
    print('two-ring grid D=%.2f  entropy for second ring %.6f  precision %.9f'%(D,x,obj(x)))
