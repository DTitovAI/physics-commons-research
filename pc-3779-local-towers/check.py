"""Patch-rank certificates, direct matrix tests and two sharpness checks."""
import itertools as it
from math import comb, sqrt, sin, pi
from collections import defaultdict
import numpy as np

P = 1000003
assert all(P%i for i in range(2,int(sqrt(P))+1))

def rank(columns):
    # Sparse column elimination with a unit pivot.
    basis = {}
    for orig in columns:
        col = {k:v%P for k,v in orig.items() if v%P}
        while col:
            k = min(col)
            v = col[k]
            if k not in basis:
                inv = pow(v,-1,P)
                basis[k] = {j:x*inv%P for j,x in col.items()}
                break
            for j,x in basis[k].items():
                nxt = (col.get(j,0)-v*x)%P
                if nxt:
                    col[j]=nxt
                else:
                    col.pop(j,None)
    return len(basis)

def mon(d,m):
    return it.combinations_with_replacement(range(d),m)

def insertions(d,q,m):
    for i in range(m):
        for word in it.product(range(q),repeat=m-1):
            for exp in mon(d,m-1):
                yield {(word[:i]+(r,)+word[i:],tuple(sorted(exp+(r,)))):1
                       for r in range(d)}

def exterior(d,word,exp):
    # Tensor product of w -> w wedge z at every output site.
    col=defaultdict(int)
    for r in it.product(range(d),repeat=len(word)):
        if any(a==b for a,b in zip(word,r)):
            continue
        pairs=tuple((min(a,b),max(a,b)) for a,b in zip(word,r))
        sgn=(-1)**sum(a>b for a,b in zip(word,r))
        col[pairs,tuple(sorted(exp+r))]+=sgn
    return {j:x for j,x in col.items() if x}

def certificate(d,q,m):
    middle=q**m*comb(d+m-1,m)
    columns={ (w,a):exterior(d,w,a) for w in it.product(range(q),repeat=m)
             for a in mon(d,m)}
    assert len(columns)==middle
    smaller=list(insertions(d,q,m))
    for s in smaller:
        val=defaultdict(int)
        for k in s:
            for j,x in columns[k].items():
                val[j]+=s[k]*x
        assert not any(val.values())
    r1,r2=rank(smaller),rank(columns.values())
    # Both ranks over C are at least the modular ranks. Composition is zero over Z.
    assert r1+r2==middle
    print(f'input={d} ambient={q} sites={m} exact ranks {r1}+{r2}={middle}')

for d,q,mmax in ((2,2,6),(2,3,3),(3,3,4),(3,4,3)):
    for m in range(1,mmax+1):
        certificate(d,q,m)

# Check a complex remainder using a non-coordinate dark vector.
rng=np.random.default_rng(3779)
s=np.array([[1,0,0,0],[0,1/sqrt(2),1/sqrt(2),0],[0,0,0,1]],complex)
w=np.array([0,1,-1,0],complex)/sqrt(2)
T=s.T@s.conj()
pw=np.outer(w,w.conj())
for scale in (1.e-5,0.02,2):
    E=scale*(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))
    theta=min(1.,np.linalg.norm(E,2))
    out=E@pw
    for z in s:
        v=(w+theta*z)/sqrt(1+theta**2)
        pv=np.outer(v,v.conj())
        a=np.outer(E@z,v.conj())*(sqrt(1+theta**2)/theta)
        b=np.outer(E@z,w.conj())/theta
        out+=a@pv-b@pw
        assert np.linalg.norm(pv@T,2)<=theta+1.e-12
    assert np.linalg.norm(out-E)<1.e-12
print('Three complex remainder splits passed.')

for n in (6,8,10):
    # Apply the actual oriented exchanges to normalized weight states.
    j=np.cos(2*pi*np.arange(n)/n)
    d=j-np.roll(j,1)
    vals=[]
    for k in range(n+1):
        src=[s for s in range(1<<n) if bin(s).count('1')==k]
        out=np.zeros(1<<n,complex)
        for s0 in src:
            for i in range(n):
                l=(i+1)%n
                x,y=(s0>>i)&1,(s0>>l)&1
                if x!=y:
                    out[s0^(1<<i)^(1<<l)]+=1j*j[i]*(y-x)/sqrt(len(src))
        for s0 in src:
            assert abs(out[s0]-1j*sum(d[i] for i in range(n) if (s0>>i)&1)
                       /sqrt(len(src)))<1.e-12
        value=np.vdot(out,out).real
        assert abs(value-k*(n-k)/(n*(n-1))*np.dot(d,d))<1.e-12
        vals.append(value)
    print(f'Ring {n} exact-action residual {sqrt(max(vals)):.8f}, half cut {abs(sum(d[1:n//2+1])):.8f}')
    p=.04
    x=.013
    theta=np.exp(-1j*x*np.arange(n+1))
    prod=abs(sum(comb(n,k)*p**k*(1-p)**(n-k)*theta[k] for k in range(n+1)))**2
    corr=abs(1-p+p*theta[-1])**2
    assert abs(prod-(1-4*p*(1-p)*sin(x/2)**2)**n)<2.e-14
    assert abs(corr-(1-4*p*(1-p)*sin(n*x/2)**2))<2.e-14
    assert 1-prod<=n*p*(1-p)*x*x
    assert 1-corr<=n*n*p*(1-p)*x*x
    assert 1-corr > n*p*(1-p)*x*x  # suppressing correlations would give a false bound
print('Flag fidelities passed. Removing cross terms fails on every correlated case.')

# Validate sparse testing without assuming number preservation.
from fractions import Fraction as Fr
def interpolate(samples,x):
    a=Fr(0)
    for i,y in samples.items():
        p=Fr(y)
        for j in samples:
            if i!=j:
                p*=Fr(x-j,i-j)
        a+=p
    return a

for N in (8,10,12):
    basis=[[] for _ in range(N+1)]
    for x in range(1<<N): basis[bin(x).count('1')].append(x)
    words=[(x,[(x>>i)&1 for i in range(N)]) for x in range(1<<N)]
    # H = density coupling + site-dependent X + a real exchange on alternating bonds.
    density=[sum(bits[i]*bits[(i+1)%N] for i in range(N)) for _,bits in words]
    means,vs,vd=[],[],[]
    for n,S in enumerate(basis):
        column=defaultdict(int)
        for x in S:
            column[x]+=density[x]
            for i in range(N):
                column[x^(1<<i)]+=(-1)**i*(1+i%3)
                if i%2==0 and ((x>>i)^(x>>(i+1)))&1:
                    column[x^(3<<i)]+=i+1
        mu=Fr(sum(column[x] for x in S),len(S))
        means.append(mu)
        vs.append(Fr(sum(a*a for a in column.values()),len(S))-mu*mu)
        g=Fr(n*(n-1),N-1)
        assert g==Fr(sum(density[x] for x in S),len(S))
        vd.append(Fr(sum(density[x]**2 for x in S),len(S))-g*g)
    for v in (vs,vd):
        sample={i:v[i] for i in (0,2,4,6,8)}
        assert all(interpolate(sample,i)==x for i,x in enumerate(v))
    assert vd[0]==vd[-1]==0 and vd[N//2]>0
    # Test the two-excitation projection for the density interaction directly.
    p=Fr(2,5)
    pair=[]
    for j in range(1,N):
        a=Fr(0)
        for n,S in enumerate(basis):
            coeff=sum(density[x]*(bits[0]-p)*(bits[j]-p) for x,bits in (words[x] for x in S))
            a+=coeff*p**n*(1-p)**(N-n)/(p*(1-p))
        assert a==(p*(1-p) if j in (1,N-1) else 0)
        pair.append(a)
    assert sum(pair)/len(pair)==2*p*(1-p)/(N-1)
    print(f'N={N} five even levels recover every variance. Mean pair output={sum(pair)/len(pair)}')

