"""Checks on finite designs, not a proof of the uniform estimates. Python 3."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod
import cmath

def pieces(measure,delta):
    # Split masses at exact rational cuts. A zone consumes max(delta,1/length).
    left=Q(0)
    rest=list(sorted(measure.items()))
    result=[]
    while rest:
        if sum(m for x,m in rest)<=delta:
            result.append(('sparse',rest))
            break
        zone=[]
        M=Q(0)
        while rest:
            x,m=rest[0]
            if M>=delta and (x-left)*M>=1:
                right=left+1/M
                break
            if x>left and (x-left)*(M+m)>=1 and M+m>=delta:
                right=x
                take=max(delta,1/(x-left))-M
                assert 0<take<=m
                zone.append((x,take))
                M+=take
                if take==m: rest.pop(0)
                else: rest[0]=(x,m-take)
                break
            zone.append(rest.pop(0))
            M+=m
        else:
            right=left+1/M
        assert M==max(delta,1/(right-left))
        if M==delta:
            result.append(('sparse',zone))
        else:
            step=delta/M**2
            # Mass cuts and regular spatial cuts. Equal grid positions are retained.
            buckets={}
            z=Q(0)
            for x,m in zone:
                while m:
                    j=z//delta
                    k=(x-left)//step
                    take=min(m,(j+1)*delta-z)
                    buckets.setdefault((j,k),[]).append((x,take))
                    z+=take
                    m-=take
            for z0 in buckets.values():
                assert sum(m for x,m in z0)<=delta
                assert z0[-1][0]-z0[0][0]<=step
                result.append(('dense',z0))
        left=right
    return result

def laws(kind,atoms):
    M=sum(m for x,m in atoms)
    y=sum(x*m for x,m in atoms)/M
    if kind=='sparse':
        ans=[(w/M,{x:M}) for x,w in atoms]
    else:
        ans=[(w/M,{x:M}) for x,w in atoms if x==y]
        D=sum(w*(y-x) for x,w in atoms if x<y)
        for a,u in atoms:
            for b,v in atoms:
                if a<y<b:
                    law={a:M*(b-y)/(b-a),b:M*(y-a)/(b-a)}
                    ans.append(((b-a)*u*v/(M*D),law))
    assert sum(p for p,q in ans)==1
    for p,q in ans:
        assert sum(q.values())==M and p>0 and len(q)<=2
        if kind=='dense': assert sum(x*w for x,w in q.items())==y*M
    for x,w in atoms:
        assert sum(p*q.get(x,0) for p,q in ans)==w
    return ans

def solve(A,b):
    n=len(b)
    A=[row[:]+[y] for row,y in zip(A,b)]
    for k in range(n):
        i=max(range(k,n),key=lambda i:abs(A[i][k]))
        A[i],A[k]=A[k],A[i]
        p=A[k][k]
        assert abs(p)>1e-13
        A[k]=[x/p for x in A[k]]
        for i in range(n):
            if i!=k:
                z=A[i][k]
                A[i]=[x-z*y for x,y in zip(A[i],A[k])]
    return [r[-1] for r in A]

def green(a,h,z,nodes):
    # Free infinite grid or continuum, followed by finite-rank perturbation.
    if h:
        k=cmath.acosh(1-z*h*h/2)
        assert k.real>0
        def f(x): return h*cmath.exp(-k*round(abs(x)/h))/(2*cmath.sinh(k))
    else:
        k=cmath.sqrt(-z)
        def f(x): return cmath.exp(-k*float(abs(x)))/(2*k)
    g=1-z*h*h/4
    b=[f(x+1) for x in nodes]
    q=solve([[(x==y)-g*float(a.get(y,0))*f(x-y) for y in nodes] for x in nodes],b)
    return f(0)+g*sum(q[i]*b[i]*float(a.get(x,0)) for i,x in enumerate(nodes)),q

samples=[
 (32,[(0,1),(1,2),(2,1),(3,2),(5,1),(7,3),(9,2),(12,2),(15,2)]),
 (64,[(0,3),(1,1),(3,2),(5,2),(121,1),(301,1),(401,1),(60000,3),(61000,2)]),
 (2,[(0,1),(1,1),(2,1),(3,1),(4,1),(5,1),(100000,5),(100002,5)]),
 (128,[(i,1) for i in range(16)]),
 (4,[(0,8),(3,8)]), (8,[(0,16)])]
trials=changes=tests=0
for L,data in samples:
    a={Q(j,L):Q(m,4) for j,m in data}
    nodes=list(a)
    for delta in [Q(1),Q(3,4),Q(1,2),Q(1,4)]:
        pieces0=pieces(a,delta)
        variants=[]
        for choice in product(*(laws(*p) for p in pieces0)):
            prob=prod(p for p,q in choice)
            b={}
            for _,q in choice:
                for x,m in q.items(): b[x]=b.get(x,0)+m
            assert sum(b.values())==sum(a.values()) and len(b)<=24/delta+1
            diff=0
            for x in nodes:
                diff+=b.get(x,0)-a[x]
                assert abs(diff)<=delta
            trials+=1
            changes+=int(b!=a)
            variants.append((prob,b))
        assert sum(p for p,b in variants)==1
        for h,z in product((0,1/L),(0.003j,0.11j,1j,16j,-16+0j,-12+1j)):
            R,u=green(a,h,z,nodes)
            average=first=second=0j
            g=1-z*h*h/4
            for p,b in variants:
                S,v=green(b,h,z,nodes)
                d=[float(b.get(x,0)-a[x]) for x in nodes]
                lin=g*sum(t*q*q for t,q in zip(d,u))
                rem=g*sum(t*q*(r-q) for t,q,r in zip(d,u,v))
                assert abs(S-R-lin-rem)<1e-7*(1+abs(R)+abs(S))
                average+=float(p)*(S-R)
                first+=float(p)*lin
                second+=float(p)*rem
                tests+=1
            assert abs(first)<1e-9 and abs(average-second)<1e-7*(1+abs(R))
print("finite distributions",len(samples)*4,"draws enumerated",trials,"changed",changes)
print("grid and continuum resolvent identities",tests)
print("mass, site, barycentre, expectation and prefix checks passed")
# Synthetic threshold shells at the borderline of cubic summability.
for power in (0.34,0.5,1,2,10):
    b=[sum(2.**(-abs(i-j))/(1+i)**power for i in range(101)) for j in range(101)]
    g=0.
    for n in range(len(b)):
        ell=next(l for l in range(n+1) if 4.**l*b[n-l]>=1)
        assert 2.**(-2*ell)<=b[n-ell]+1e-14
        g+=2.**(-6*ell)
    assert g<=64/63*sum(x**3 for x in b)+1e-12
print("dyadic charging checks",5*101)

