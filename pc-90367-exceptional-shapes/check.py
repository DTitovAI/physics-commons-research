"""Checks of the cut derivative and an independent low-order pencil calculation."""
from fractions import Fraction as F
from math import comb, exp, log, sqrt
from itertools import permutations, combinations

assert __debug__

def discrete(n,a):
    # A separate three-atom law to test the cut factors.
    V=(1.,2.,5.); base=(.65,.27,.08)
    tilt=[(v/5)**a for v in V]
    s=sum(x*y for x,y in zip(base,tilt))
    k=[n*x/s for x in tilt]
    result=[]
    for i in range(3):
        if i==2:
            result.append((0.,1.,0.,0.))
            continue
        left,right=0.,1.
        def mom(j,p):
            return sum(base[t]*k[t]**j*exp(-k[t]*p) for t in range(i+1))
        for _ in range(64):
            p=(left+right)/2
            if 1-mom(0,p)>p: left=p
            else: right=p
        h=mom(1,p); dh=h-p*mom(2,p)/(1-h)
        u=(1-n)*h/(n*(1-h))
        du=(1-n)*dh/(n*(1-h)**2)-h/(n*(1-h))
        result.append((p,u,p*h/(1-h),du))
    def mass(idx,i):
        return result[i][idx]-(result[i-1][idx] if i else (1 if idx==0 else 0))
    B=0.; reverse=0.; M=0.
    for i,v in enumerate(V):
        M+=-mass(0,i)*v
        for j,u in enumerate(V):
            pr=-mass(0,i)*mass(1,j)
            B+=pr*2*(sqrt(u)-sqrt(max(0,u-v)))
            reverse+=pr*2*(sqrt(v)-sqrt(max(0,v-u)))
    return result,B*n/((1-n)*M),reverse*n/((1-n)*M)

def test_cut():
    maxerr=0.; e=1e-6; count=0
    for a in [0.,.7,5.,30.]:
        for n in [.01,.25,.8,.99,.9999]:
            mid,b,rev=discrete(n,a)
            lo,l,_=discrete(n*exp(-e),a); hi,h,_=discrete(n*exp(e),a)
            for j,r in enumerate(mid):
                for i in (0,1):
                    err=abs((hi[j][i]-lo[j][i])/(2*e)-r[i+2])
                    maxerr=max(err,maxerr); count+=1
                    assert err<1e-7
                assert abs((1-n)*r[3])<=2+1e-10
            if n>.99 or a>10: assert h>l
            if n==.8 and a==.7:
                print("directed vs reversed, auxiliary law",round(b,6),round(rev,6))
                assert abs(b-rev)>.01
    print("cut derivative checks",count,"max finite difference error < 1e-7",maxerr<1.e-7)

# Independent finite algebra at q=1/2, gamma=beta=a=log(2)/B.
# Parent measure du/u (normalization absorbed), child measure 2 dv/v^2.
# L is the formal symbol for log(2). Evaluate AFTER integrating at L=1,
# solely as a polynomial nonvanishing test, not a numerical approximation.
def J(p,k,L):
    # integral_1^2 u^(p-1) log(u)^k du
    if p==0: return L**(k+1)/F(k+1)
    if k==0: return (F(2)**p-1)/p
    return (F(2)**p*L**k-k*J(p,k-1,L))/p

def row(j,L=F(1)):
    def AB(k):
        A=J(j,k,L)
        dif=F(0)
        for i in range(j+1):
            g=J(j-1,k+1,L) if i==1 else (J(j-1,k,L)-J(j-i,k,L))/(i-1)
            dif+=2*(-1)**i*comb(j,i)*g
        return A,(A-dif)/(j-F(1,2))
    a,b=AB(0)
    # The tilt derivative with unnormalized parent law differs from
    # the normalized one by a multiple of the first column.
    return [(a,b),AB(1),(j*a,(j-1)*b)]

def minor(ids):
    rows=[row(i) for i in ids]
    c=[F(0)]*4
    for p in permutations(range(3)):
        even=sum(p[i]>p[j] for i,j in combinations(range(3),2))%2==0
        q=[F(1 if even else -1)]
        for i in range(3):
            a,b=rows[i][p[i]]
            q=[a*x+b*y for x,y in zip(q+[0],[0]+q)]
        c=[x+y for x,y in zip(c,q)]
    return c

def det(matrix):
    a=[r[:] for r in matrix];d=F(1)
    for i in range(len(a)):
        k=next((j for j in range(i,len(a)) if a[j][i]),None)
        if k is None: return 0
        if k!=i: a[k],a[i]=a[i],a[k]; d=-d
        d*=a[i][i]
        for j in range(i+1,len(a)):
            s=F(a[j][i])/a[i][i]
            a[j]=[x-s*y for x,y in zip(a[j],a[i])]
    return d

def test_pencil():
    a=minor((1,2,3)); b=minor((2,3,4))
    matrix=[[0]*i+c+[0]*(2-i) for c in [a,b] for i in range(3)]
    d=det(matrix)
    print("two cubic minors at formal L=1",*[str(x) for x in a+b])
    print("Sylvester determinant",d)
    assert d!=0

if __name__=="__main__":
    test_cut()
    test_pencil()

# The integral for the fixed star in section 6, q=1/2.
    def neg_overlap(x):
        return log(x*(x-1))-4*log(sqrt(x-1)+sqrt(x))+4*log(2.)
    limit=neg_overlap(3.)
    assert limit<-.01
    assert limit<neg_overlap(3.+1.e-6)<neg_overlap(3.+.1)<0.
    assert abs(limit-neg_overlap(3.+1.e-6))<1.e-7
    print("conditional resonance",round(limit,9))
