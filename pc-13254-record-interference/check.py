"""Finite checks. The count laws use exact rational arithmetic after node choice."""
from fractions import Fraction as F
from math import comb, sqrt, prod, factorial
from itertools import combinations
from functools import lru_cache
import numpy as np

def falling(w,j):
    return prod(w-i for i in range(j))

def solve(A,b):
    R=[list(map(F,row))+[F(x)] for row,x in zip(A,b)]
    n=len(R)
    for j in range(n):
        i=next(i for i in range(j,n) if R[i][j])
        R[i],R[j]=R[j],R[i]
        R[j]=[v/R[j][j] for v in R[j]]
        for i in range(n):
            if i!=j:
                R[i]=[u-R[i][j]*v for u,v in zip(R[i],R[j])]
    return [row[-1] for row in R]

def lattice(k,m=10**8,p=F(1,4),eps=F(1,4)):
    r=k//2
    C=factorial(r)*(p*(1-p)/(1-2*p)**2)**r
    if k%2: C*=p/(1-p)
    q=(1-eps)*C/m**r
    s=q*((1-2*p)/p)**k if k%2 else F(0)
    def quad(size):
        nodes,weights=np.polynomial.hermite_e.hermegauss(size)
        return {round(float(m*p)+sqrt(m*p*(1-p))*x):
                F(float(w)).limit_denominator(10**12)
                for x,w in zip(nodes,weights/weights.sum())}
    free=list(quad(k+1))
    fixed={x:(1-eps)*w for x,w in quad(r).items() if x not in free}
    assert len(free)==k+1
    f=lambda x,j:(1-q-s)*falling(x,j)+q*falling(m-x,j)
    A=[[f(x,j) for x in free] for j in range(k+1)]
    b=[falling(m,j)*p**j-s*falling(0,j)-sum(w*f(x,j) for x,w in fixed.items())
       for j in range(k+1)]
    central={**fixed,**dict(zip(free,solve(A,b)))}
    assert min(central.values())>0 and sum(central.values())==1
    assert 0<min(central) and max(central)<m/2
    z={x:w*(1-q-s) for x,w in central.items()}
    z.update({m-x:w*q for x,w in central.items()})
    if s: z[0]=s
    for j in range(k+1):
        assert sum(w*falling(x,j) for x,w in z.items())==falling(m,j)*p**j
    if k%2:
        # Dropping the endpoint and simply putting its weight back centrally
        # destroys the exact odd moment.
        assert s*sum(w*((x-m*p)**k-(-m*p)**k) for x,w in central.items())>0
    H=sum(sqrt(w*z.get(m-x,0)) for x,w in z.items())
    assert abs(H/(2*sqrt(q*(1-q-s)))-1)<1e-11
    print(f'k={k}, m={m}, {len(z)} masses, exact factorial moments OK, H/(2 sqrt(C/m^r))={H/(2*sqrt(C/m**r)):.7f}')

def pairwise(m,p):
    p=F(str(p))  # exact lattice brackets, including B=1 at m=1
    A=m*(1-2*p)
    B=A*A+4*m*p*(1-p)
    grid=range(m%2,m+1,2)
    a=max(x for x in grid if x*x<=B)
    b=min(x for x in grid if x*x>=B)
    nu={a:1} if a==b else {a:(b*b-B)/(b*b-a*a),b:(B-a*a)/(b*b-a*a)}
    def mean(t):
        return sum(w*t*x*x/sqrt(1+t*t*x*x) for x,w in nu.items())
    lo,hi=0.,1.
    while mean(hi)<A: hi*=2
    for _ in range(90):
        t=(lo+hi)/2
        if mean(t)<A:lo=t
        else:hi=t
    z=np.zeros(m+1)
    for x,w in nu.items():
        bias=t*x/sqrt(1+t*t*x*x)
        for sign in (-1,1):
            z[(m-sign*x)//2]+=w*(1+sign*bias)/2
    for j in range(3):
        assert abs(sum(w*falling(x,j) for x,w in enumerate(z))-falling(m,j)*p**j)<1e-9
    H=sum(np.sqrt(z*z[::-1]))
    assert H<=sqrt(1-A*A/B)+1e-10
    # Check a dual upper bound on EVERY signed count.
    f=lambda x:sqrt(1+t*t*x*x)
    slope=(f(b)-f(a))/(b*b-a*a) if b!=a else t*t/(2*f(a))
    for x in range(-m,m+1,2):
        assert f(a)+slope*(x*x-a*a)+1e-10>=f(x)
    assert abs(H-(f(a)+slope*(B-a*a)-t*A))<1e-9
    # Check the actual hidden square-root amplitudes and parity probability.
    if m<=9:
        amp=np.array([sqrt(z[i.bit_count()]/comb(m,i.bit_count())) for i in range(1<<m)])
        assert abs(np.linalg.norm(amp+amp[::-1])**2/4-.5-H/2)<1e-10
    return H

def support(n):
    # Any nonzero two-bit Pauli support may turn into any other nonzero support
    # under a paid gate. Compare layers of disjoint gates with interval covers.
    bits=int.bit_count
    @lru_cache(None)
    def one(mask,j):
        if j+1>=n:return {mask:0}
        out=dict(one(mask,j+1))
        if mask&(3<<j):
            for pos in (1,2,3):
                changed=(mask&~(3<<j))|(pos<<j)
                for final,cost in one(changed,j+2).items():
                    out[final]=min(out.get(final,100),cost+1)
        return out
    count=0
    for ell in range(1,min(3,n)+1):
        reachable={v:0 for v in range(1,1<<n) if bits(v)<=ell}
        for h in range(4):
            if h:
                new={}
                for v,g in reachable.items():
                    for w,c in one(v,0).items():
                        new[w]=min(new.get(w,100),g+c)
                reachable=new
            for v in range(1,1<<n):
                sites=[i for i in range(n) if v&(1<<i)]
                best=100
                for groups in range(1,min(len(sites),ell)+1):
                    for cuts in combinations(range(1,len(sites)),groups-1):
                        seq=(0,)+cuts+(len(sites),)
                        sizes=[sites[j-1]-sites[i]+1 for i,j in zip(seq,seq[1:])]
                        if max(sizes)<=max(1,2*h):best=min(best,sum(sizes)-groups)
                assert best==reachable.get(v,100)
                count+=1
            for g in range(n):
                largest=max(bits(v) for v,c in reachable.items() if c<=g)
                assert largest==min(n,ell+g,max(1,2*h)*ell)
    return count

def flags(M,p):
    A=np.zeros((4,2**M))
    B=np.zeros_like(A)
    u=np.sqrt([1-p,p])
    v=u*np.array([1,-1])
    for i in range(1<<M):
        j=i.bit_count()
        vis=v if abs(M-2*j)<=1 else u
        A[:2,i]=vis*sqrt(p**j*(1-p)**(M-j))
        B[2:,i]=vis[::-1]*sqrt((1-p)**j*p**(M-j))
    np.testing.assert_allclose(A[:2]**2,(B[2:,::-1][::-1])**2,atol=1e-13)
    np.testing.assert_allclose(A[:2]**2,u[:,None]**2*(A**2).sum(axis=0),atol=1e-13)
    mix=(A@A.T+B@B.T)/2
    coherent=(A+B)@(A+B).T/2
    flip=np.eye(4)[[0,1,3,2]]
    perp=np.array([-u[1],u[0]])
    Q=np.outer(perp,perp)
    seen=flip.T@np.kron(np.eye(2),Q)@flip
    signal=flip.T@np.kron(np.array([[0,1],[1,0]]),Q)@flip
    b=2*sqrt(p*(1-p))
    rate=b*b*sum(comb(M,j)*p**j*(1-p)**(M-j) for j in {M//2,(M+1)//2})
    for mat,expected in ((mix,0),(coherent,b if M%2 else 1)):
        assert abs(np.trace(seen@mat)-rate)<1e-11
        assert abs(np.trace(signal@mat)/rate-expected)<1e-11

def forestcheck():
    # Independent support and cone recursions on every labelled simple graph
    # on four vertices. Nontrivial starting supports, up to two terminals.
    edges=list(combinations(range(4),2))
    cases=0
    for graph in range(1<<len(edges)):
        masks=[(1<<a)|(1<<b) for i,(a,b) in enumerate(edges) if graph>>i&1]
        pairs=[(a,b) for a,b in combinations(masks,2) if a&b==0]
        schedules=[()]+[(a,) for a in masks]+pairs
        for terminal in range(1,16):
            if terminal.bit_count()>2:continue
            cones={terminal:0}
            measured={v:0 for v in range(1,16) if (v&terminal)==v}
            for depth in range(1,4):
                forward={}
                allm={}
                for layer in schedules:
                    for S,g in cones.items():
                        if any((e&S).bit_count()!=1 for e in layer):continue
                        grown=S|sum(layer)
                        forward[grown]=min(forward.get(grown,100),g+len(layer))
                    for S,g in measured.items():
                        targets={S}
                        for e in layer:
                            if e&S==0:continue
                            targets={(v&~e)|x for v in targets for x in (e,e&-e,e^(e&-e))}
                        for v in targets:
                            allm[v]=min(allm.get(v,100),g+len(layer))
                cones,measured=forward,allm
                for v in range(1,16):
                    opt=min((g for S,g in cones.items() if (v&S)==v),default=100)
                    assert opt==measured.get(v,100)
                    cases+=1
    return cases

def noisy(k,p,eps):
    lam=eps/(1+2*k)
    p0=(p-lam)/(1-2*lam)
    def counts(m):
        return np.array([comb(m,j)*((1-lam)*p0**j*(1-p0)**(m-j)+
                         lam*(1-p0)**j*p0**(m-j)) for j in range(m+1)])
    for h in range(1,k+1):
        z=counts(h)
        approx=sum(abs(z[j]-comb(h,j)*p**j*(1-p)**(h-j)) for j in range(h+1))/2
        assert approx<=eps and abs(sum(j*z[j] for j in range(h+1))-h*p)<1e-12
    z=counts(140)
    assert sum(np.sqrt(z*z[::-1]))>=2*sqrt(lam*(1-lam))-1e-12

if __name__=='__main__':
    for k in range(2,8):lattice(k)
    for m in range(1,61):
        for p in (.08,.2,.25,.375,.46):
            H=pairwise(m,p)
            assert (2*sqrt(p*(1-p)))**m<=H+1e-10
    print('300 finite pairwise primal-dual checks OK, H(10,2,1/4)=%.9f'%pairwise(10,.25))
    print('Exact line support costs checked:',sum(support(n) for n in range(2,9)))

    for M in range(1,13):
        for p in (.15,.3,.43):flags(M,p)
    for k in range(2,9):
        for eps in (.0001,.01,.05):noisy(k,.24,eps)
    print("36 flag experiments and 21 approximate-marginal tests OK")
    print("Graph supports checked on all four-site graphs:",forestcheck())
