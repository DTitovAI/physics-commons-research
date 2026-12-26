"""Independent finite checks by forward time stepping. All comparisons are exact."""
from fractions import Fraction as Q
from itertools import product

def A(x):
    a,b=x
    return 2*a+b,a+b
def power(x,n):
    for _ in range(abs(n)):
        a,b=x
        x=A(x) if n>0 else (a-b,2*b-a)
    return x
def add(x,y):
    return tuple(i+j for i,j in zip(x,y))
def dot(x,y):
    return sum(i*j for i,j in zip(x,y))
def advance(a,z,rho,innov,start,reset=False):
    if len(a)==1:
        return (A(add(a[0],z)),),add(tuple(rho*r for r in z),innov[start])
    t,w=advance(a[1:],z,rho,innov,start,reset)
    v,w=advance(t,z if reset else w,rho,innov,start+(1<<(len(a)-2)),reset)
    return (A(add(a[0],a[1])),)+v,w
def synchronous(a,z,rho,innov):
    u=list(a)
    d=len(a)-1
    for j,eps in enumerate(innov):
        prev=u.copy()
        for i in range(d+1):
            if j%(1<<(d-i))==0:
                u[i]=A(add(prev[i],prev[i+1] if i<d else z))
        z=add(tuple(rho*r for r in z),eps)
    return tuple(u),z

def plus(f,g):
    s=f.copy()
    for k,v in g.items():
        s[k]=s.get(k,0)+v
    return s
def step(f):
    return {(j,e+1):v for (j,e),v in f.items()}
def forward(d,H):
    # Keep each formal coefficient indexed by noise tick and cat exponent.
    a=[{}]
    for j in range(H<<d):
        a.append(step(plus(a[-1],{(j,0):1})))
    for _ in range(d):
        b=[{}]
        for j in range((len(a)-1)//2):
            b.append(step(plus(b[-1],a[2*j])))
        a=b
    return a

def check():
    broken=0
    for d,rho in product(range(1,6),[Q(0),Q(3,4),Q(999999,1000000),Q(1)]):
        a=tuple((i,-2*i-1) for i in range(d+1))
        z=(3,1)
        # Fixed additive innovations for indexing checks, not random draws.
        eps=[((j+2)%7,1-j%4) for j in range(1<<d)]
        expected=synchronous(a,z,rho,eps)
        assert advance(a,z,rho,eps,0)==expected
        broken+=advance(a,z,rho,eps,0,True)!=expected
    assert broken>0
    print("memory recursion: 20 exact cases agree, deliberate resets detected in",broken)
    H=6
    for d in range(7):
        a=forward(d,H)
        assert a[0]=={} and a[1]==({} if d else {(0,1):1})
        assert a[2]=={(0,d+2):1,(1,d+1):1}
        for m,f in enumerate(a[2:],2):
            e=d+2+((m-2)<<d)
            assert max(k[1] for k in f)==e and f[0,e]==1
            assert all(w>0 for w in f.values()) and sum(f.values())<=(H<<d)**(d+1)
        h=power((1,0),-d-1)
        assert power(h,d+1)==(1,0)
        v=power(h,d+2)
        for rho in [Q(0),Q(1,3),Q(9999,10000),Q(1)]:
            signature=dot(v,v)+1+2*rho*dot(v,(1,0))
            assert signature==6+4*rho
        print("d =",d,"max powers",*[max(e for j,e in f) for f in a[2:]],"test",h)
    for p,q in product(range(-80,81),repeat=2):
        if p or q:
            assert abs(p*p-p*q-q*q)>=1
    # Conservative comparison for the last nonzero time >=3.
    # lambda>2, R<=3^d, c0=1/4 works by Cauchy-Schwarz in (6).
    for d in range(10,17):
        assert 72*H*9**d*(H<<d)**(d+1) < (1<<(1<<d))
    print("quadratic norm check on [-80,80]^2, dominance check H=6 d=10..16")
if __name__=='__main__':
    check()
