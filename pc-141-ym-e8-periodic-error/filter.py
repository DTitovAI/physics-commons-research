"""Exact arithmetic checks of measured moments and the signed certificate."""
from fractions import Fraction as F
from math import comb
import json

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def mul(x,y):
    out=[F(0)]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            out[i+j]+=a*b
    return out

def val(P,x):
    return sum(a*x**i for i,a in enumerate(P))

def run(S,M,h,r,scale):
    Z=sum(s**M for s in S)
    unit=Z if h==M else scale**h
    assert unit**M==Z**h
    tau=F(h,M)
    p=[s**M/Z for s in S]
    x=[(1-s**h/unit)/tau for s in S]
    t=len(S)
    d=[F(i**2-5*i+1,i+1) for i in range(t)]
    A=[[s**r*d[i] if j==i else F(i-j,23)*scale**r
        for j in range(t)] for i,s in enumerate(S)]
    u=1
    v=M-2*r-u
    assert v>0
    z=lambda m:sum(s**m for s in S)
    m=lambda j:sum(s**(M+j*h-r)*A[i][i] for i,s in enumerate(S))/z(M+j*h)
    avg=m(0)
    b=[v0-avg for v0 in d]
    C=sum(si**v*sj**u*(A[j][i]-(si**r*avg if i==j else 0))**2
          for i,si in enumerate(S) for j,sj in enumerate(S))/z(M)
    assert C>=dot(p,[a*a for a in b])
    R=[z(M+j*h)/(Z*unit**j) for j in range(11)]
    U=[a*(m(j)-avg) for j,a in enumerate(R)]
    def transform(seq):
        return [sum((-1)**j*comb(l,j)*seq[j] for j in range(l+1))/tau**l
                for l in range(len(seq))]
    moments=transform(R)
    marks=transform(U)
    for l in range(11):
        assert moments[l]==dot(p,[a**l for a in x])
        assert marks[l]==dot(p,[a**l*e for a,e in zip(x,b)])
    checks=0
    def verify(P,q):
        V=dot(mul(P,P),moments)
        W=dot(P,marks)
        assert q<=p[0]<=V and val(P,x[0])>=1
        assert (b[0]-W/V)**2<=C*(1/q-1/V-(1-dot(P,moments)/V)**2)
        return V,W
    for power in range(5):
        H=[F(1)]
        for _ in range(power):
            H=mul(H,[1,-tau])
        h2=mul(H,H)
        z0=dot(h2,moments[1:])/dot(h2,moments)
        q=(1-tau*z0)**int(1/tau)
        P=[a/(1-tau*z0)**power for a in H]
        verify(P,q)
        checks+=1
    # Exhausted support. Repeated non-top eigenvalues are grouped.
    P=[F(1)]
    for y in sorted(set(x))[1:]:
        P=mul(P,[y/(y-x[0]),-1/(y-x[0])])
    V,W=verify(P,p[0])
    assert V==dot(P,moments)==p[0] and W/V==b[0]
    if h==M:
        for j in range(1,6):
            q=R[j+1]/R[j]
            P=[F(comb(j,l)*(-1)**l,q**j) for l in range(j+1)]
            V,W=verify(P,q)
            assert V==R[2*j]/q**(2*j) and W==U[j]/q**j
            checks+=1
    return checks+1

models=0
proof_checks=0
# S is deliberately not vacuum-normalized.
for s in [F(1,7),F(7,3),F(11)]:
    for data in [[12,4,3],[4,3],[7,4,4]]:
        D=sum(i*i for i in data)
        root=int(D**0.5)
        if root*root==D:
            proof_checks+=run([s*i for i in data],2,1,0,s*root)
            models+=1
    for M in (4,5,9):
        for r in range((M-2)//2+1):
            for data in [[9,7,5,3],[7,6,6,4,2],[101,100,2],[8,1]]:
                proof_checks+=run([s*i for i in data],M,M,r,s)
                models+=1
# Two-ratio isolation with certified scaled squared version of (10).
counts=[]
for data in [[8,7,5],[101,100],[11,3,2,1],[3,2,2,2,2],[3,1,1,1,1]]:
    p=[F(i,sum(data)) for i in data]
    R=lambda j:sum(t**(j+1) for t in p)
    b=[F(i*i-2*i) for i in range(len(data))]
    avg=sum(t*y for t,y in zip(p,b))
    b=[y-avg for y in b]
    C=sum(t*y*y for t,y in zip(p,b))
    for j in range(1,501):
        q=R(j+1)/R(j)
        D=R(j)/q**(j+1)-1
        assert p[0]>=q and (p[1]/p[0])**(j+1)<=D
        if D<1:
            break
    assert D<1
    counts.append(j)
    for l in (j+1,2*(j+1),3*(j+1)):
        error=abs(sum(t**(l+1)*y for t,y in zip(p,b))/R(l)-b[0])
        # Compare (error*q/theta**l)^2 with C*(1+1/sqrt(q))^2
        rhs=C*(1+1/q)
        rem=(error*q)**2/D**(2*(l//(j+1)))-rhs
        assert rem<=0 or rem**2<=4*C*C/q
print(json.dumps(dict(regulators=models,verified=proof_checks,isolation_indices=counts)))
