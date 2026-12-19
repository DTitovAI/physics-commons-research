"""Check true marginal, exterior and free refreshes on a finite mixed system."""
from itertools import product
import numpy as np
n=6
sp=np.array(list(product([-1,1],repeat=n)))
N=len(sp)
ids=np.arange(N)
terms={(0,1):.8,(1,4):-.7,(3,):.4,(2,3,5):-.6,
       (0,1,2,3):.5,(1,2):.37,(0,3,4,5):-.83,(2,5):.6}
def prob(logw):
    y=np.exp(logw-np.max(logw))
    return y/y.sum()
def model(B):
    return sum(v*np.prod(sp[:,e],axis=1) for e,v in terms.items() if set(e)<=set(B))
logw=model(range(n))
pi=prob(logw)
def update(i):
    out=np.zeros((N,N))
    flip=ids^(1<<(n-1-i))
    out[ids,flip]=pi[flip]/(pi[flip]+pi)
    out[ids,ids]=1-out[ids,flip]
    return out
P=[update(i) for i in range(n)]
G=sum(P)-n*np.eye(N)
r=np.sqrt(pi)
Q=G*r[:,None]/r
assert np.max(abs(Q-Q.T))<1e-13
eig,V=np.linalg.eigh(Q)
def state(t):
    p=(((np.ones(N)/N/r) @ V)*np.exp(t*eig)) @ V.T*r
    assert abs(p.sum()-1)<1e-11 and p.min()>0
    return p
def marginal(B):
    bins=((sp[:,B]+1)//2) @ (2**np.arange(len(B)-1,-1,-1))
    return np.eye(2**len(B))[bins]
def tv(x): return np.sum(abs(x))/2
B=(0,1,2,3)
R=marginal(B)
free=prob(model(B)) @ R
for t in (.01,.23,1.,4.):
    p=state(t)
    z=p @ R
    derivative=p @ G @ R @ np.log(z/free)
    by_logit=0.
    upper=0.
    maxdiff=0.
    for i in B:
        def cond(x):
            a,b=np.moveaxis(x.reshape((2,)*len(B)),i,0)
            return b/(a+b),a+b
        cur,mass=cond(z)
        avg,after=cond(p @ P[i] @ R)
        ref,_=cond(free)
        assert np.max(abs(mass-after))<1e-13
        logit=lambda x: np.log(x/(1-x))
        tail=sum(abs(w) for e,w in terms.items() if i in e and not set(e)<=set(B))
        assert np.max(abs(logit(avg)-logit(ref)))<=2*tail+1e-10
        by_logit+=np.sum(mass*(avg-cur)*(logit(cur)-logit(ref)))
        upper+=2*tail-4*np.sum(mass*(cur-avg)**2)
        assert abs(tv((p-p @ P[i]) @ R)-np.sum(mass*abs(cur-avg)))<1e-12
        maxdiff=max(maxdiff,float(np.max(abs(avg-ref))))
    assert maxdiff>.02
    assert abs(derivative-by_logit)<1e-11 and derivative<=upper+1e-12
    def ent(t):
        z=state(t) @ R
        return z @ np.log(z/free)
    h=1e-5
    fd=(ent(t+h)-ent(t-h))/(2*h)
    assert abs(fd-derivative)<1e-8
    print('time',t,'dH %.9f max-refresh-difference %.7f derivative-error %.2e'%(
        derivative,maxdiff,abs(fd-derivative)))
# Check fibre minorization and conditional comparison, without truncating exterior.
op=np.eye(N)
for i in B:op=op @ P[i]
ext=marginal((4,5))
match=ext @ ext.T
PB=match*pi/(match @ pi)[:,None]
S=sum(abs(w)*len(set(e)&set(B)) for e,w in terms.items())
eps=np.exp(-2*S)
assert np.min(op[match==1])>=eps/2**len(B)
assert np.max(abs(PB @ op-PB))<1e-12
p=state(.21)
assert eps*tv(p-p @ PB)<=sum(tv(p-p @ P[i]) for i in B)
print('conditional sweep and block Gibbs checks passed')
