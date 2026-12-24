"""Standalone consistency checks using Python only. No sampling of a continuum theory."""
from itertools import permutations, product
from math import exp, sqrt, fsum, log, log1p
from fractions import Fraction as Q

assert __debug__
def close(a,b,tol=4e-11):
    assert abs(a-b)<=tol*max(1,abs(a),abs(b)),(a,b)
def mul(A,B):
    cols=list(zip(*B))
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in A]
def mv(A,v):
    return [sum(a*b for a,b in zip(row,v)) for row in A]
def norm(v):
    return sqrt(sum(a*a for a in v))
def unit(v):
    n=norm(v)
    return [x/n for x in v]
def err(A,B):
    return max(abs(x-y) for r,s in zip(A,B) for x,y in zip(r,s))
def tr(A):
    return fsum(row[i] for i,row in enumerate(A))
def top(A):
    v=unit([1.]*len(A))
    for _ in range(5000):
        y=mv(A,v)
        vn=unit(y)
        if norm([a-b for a,b in zip(v,vn)])<1e-14:
            return norm(y)
        v=vn
    raise ValueError("top iteration")
def singular(K):
    kt=list(zip(*K))
    v=unit([1.]*len(kt))
    for _ in range(5000):
        y=mv(K,v)
        vn=unit(mv(kt,unit(y)))
        if norm([a-b for a,b in zip(v,vn)])<1e-14:
            return norm(y)
        v=vn
    raise ValueError("affinity iteration")

# Four directions, three spatial links on a one-site spatial torus,
# finite nonabelian S3 in its faithful 2-dimensional standard representation.
# A nonconstant spatial action and a nontrivial vertex gauge projection remain.
G=list(permutations(range(3)))
mulG=lambda a,b:tuple(a[k] for k in b)
inv=lambda a:tuple(a.index(k) for k in range(3))
def conj(g,a):return mulG(mulG(g,a),inv(g))
def cls(a):return (3,1,0).index(sum(x==i for i,x in enumerate(a)))
def comm(a,b):return mulG(conj(a,b),inv(b))
O=sorted({tuple(sorted({tuple(conj(g,a) for a in x) for g in G}))
          for x in product(G,repeat=3)})
assert sum(map(len,O))==216 and len(O)==49
def wilson(beta):
    # One-edge counting-measure kernel, before division by 6.
    t,c=exp(-beta),exp(-1.5*beta)
    a,d,l=sqrt(1+3*t+2*c),sqrt(1-3*t+2*c),sqrt(1-c)
    C=[1,t,c]
    H=[(a+d+4*l)/6,(a-d)/6,(a+d-2*l)/6]
    assert min(H)>0
    for x,y in product(G,repeat=2):
        close(fsum(H[cls(mulG(inv(x),z))]*H[cls(mulG(inv(y),z))] for z in G),
              C[cls(mulG(inv(x),y))])
    def coeff(q,x,y):
        return q[cls(mulG(inv(x[0]),y[0]))]*q[cls(mulG(inv(x[1]),y[1]))]*q[cls(mulG(inv(x[2]),y[2]))]
    def wt(x):
        return sqrt(C[cls(comm(x[0],x[1]))]*C[cls(comm(x[0],x[2]))]*C[cls(comm(x[1],x[2]))])
    W=[wt(o[0]) for o in O]
    assert max(W)-min(W)>.1
    # In the normalized basis of orbit indicators.
    def kernel(q,i,j):
        return sqrt(len(O[i])/len(O[j]))*fsum(coeff(q,O[i][0],y) for y in O[j])
    r=range(len(O))
    S=[[W[i]*W[j]*kernel(C,i,j)/216 for j in r] for i in r]
    B=[[W[i]*kernel(H,i,j)/sqrt(216) for j in r] for i in r]
    assert err(S,list(zip(*S)))<1e-15
    assert err(S,mul(B,list(zip(*B))))<1e-15
    # Evaluate transfer again by averaging the independent temporal link.
    for i,j in [(0,5),(11,39),(17,48),(22,4),(9,9)]:
        avg=fsum(coeff(C,O[i][0],tuple(conj(g,a) for a in O[j][0])) for g in G)/6
        close(S[i][j],W[i]*W[j]*sqrt(len(O[i])*len(O[j]))*avg/216)
    # Cancel a common scalar to improve conditioning.
    u=top(S)
    S=[[x/u for x in row] for row in S]
    B=[[x/sqrt(u) for x in row] for row in B]
    powS=[[[int(i==j) for i in r] for j in r]]
    for _ in range(40):powS.append(mul(powS[-1],S))
    for b in [4,5,12,13]:
        M=3*b+1
        K=powS[b//2] if not b%2 else mul(powS[b//2],B)
        z=tr(powS[b])
        assert err(mul(K,list(zip(*K))),powS[b])<2e-13
        p=[[x*x/z for x in row] for row in K]
        close(sum(map(sum,p)),1)
        x=list(map(sum,p));y=list(map(sum,zip(*p)))
        tv=fsum(abs(p[i][j]-x[i]*y[j]) for i in r for j in r)/2
        affinity=singular([[sqrt(x) for x in row] for row in p])
        close(affinity**2,1/z)
        assert 1-affinity<=tv+1e-11 and tv<=3*sqrt(max(0,1-1/z))+1e-11
        R=z/tr(powS[M])**(b/M)
        assert z**(1-b/M)-1e-11<=R<=z+1e-11
        print("S3 beta=%g b=%2d TV=%.7g A^2=%.10g R=%.10g"%(beta,b,tv,affinity**2,R))
    assert err(B,list(zip(*B)))>1e-5
    assert err(mul(B,B),S)>1e-6
for beta in (1.5,2.5):wilson(beta)
for b in (4,10,20,40):
    d=2**b
    # eta = 1/2, one-spin correlation on the ring, top weight of full system
    corr=2*2**(-b/2)/(1+2**(-b))
    p=exp(-d*log1p(2**(-b)))
    assert p<.39
    print("tensor b=%d one-spin TV=%.7g all-spin p0=%.9g"%(b,corr/2,p))
for b in (5,11,41):
    t=Q(1,2**b)
    d=(1/t)**b
    assert d*t**b==1 and d*t**(b+1)==t
print("PASS: sections, noncommutation, invisible multiplicity and odd-rounding controls")
