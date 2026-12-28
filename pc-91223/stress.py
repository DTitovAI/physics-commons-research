"""Floating diagnostic, independent of the rational certificate. Fixed seed."""
import random
from cmath import exp
from math import pi,acos,cos,sqrt
if not __debug__:raise SystemExit("Run without -O")
rng=random.Random(882)
I=range(3)
def mul(A,B):
    return [[sum(A[i][h]*B[h][j] for h in I) for j in I] for i in I]
def dag(A):return [[A[j][i].conjugate() for j in I] for i in I]
def plus(A,B,a=1):return [[A[i][j]+a*B[i][j] for j in I] for i in I]
def tr(A):return sum(A[i][i].real for i in I)
def eye(t):return [[t if i==j else 0 for j in I]for i in I]
def det(A):
    return sum(A[0][i]*(A[1][(i+1)%3]*A[2][(i+2)%3]-A[1][(i+2)%3]*A[2][(i+1)%3]) for i in I).real
def eig(A):
    s=sqrt(tr(mul(A,A))/6)
    h=acos(max(-1,min(1,det(A)/(2*s**3))))/3
    return sorted(2*s*cos(h+2*pi*j/3) for j in I)
def unitary():
    cols=[]
    for j in I:
        x=[complex(rng.gauss(0,1),rng.gauss(0,1)) for i in I]
        for y in cols:
            s=sum(a.conjugate()*b for a,b in zip(y,x))
            x=[b-s*a for a,b in zip(y,x)]
        t=sqrt(sum(abs(b)**2 for b in x))
        cols.append([b/t for b in x])
    return dag(cols)
def one():
    U=unitary()
    h=rng.uniform(.001,.148)
    v=h*rng.random()/2
    R=mul(mul(U,[[[1-h,h-v,v][i] if i==j else 0 for j in I] for i in I]),dag(U))
    p=tr(mul(R,R)); e=(1-sqrt(2*p-1))/2
    l=1-e; a=l+e*e/(4-6*e)
    u=e*l/2
    D=plus(plus(mul(R,R),R,u-1),eye(u))
    assert abs(tr(D))<1e-11 and tr(mul(D,D))<=e*e*(l-u)**2/2+1.5*(u*e)**2+1e-12
    return R,p,e,l,a,D,[U[i][0] for i in I]
tested=wrong=0
for step in range(4000):
    X,Y=one(),one()
    A,P,_,_,_,D,_=X; B,Q,_,_,_,E,_=Y
    H=plus(A,B,-1);ev=eig(H)
    L=max(ev[2],-ev[0])
    if not .81<L<.867:continue
    t=tr(mul(A,B))
    raw=det(A)-det(B)+(P-Q)*(1-t)/4+tr(mul(E,A))-tr(mul(D,B))
    assert abs(raw-det(H))<1e-10
    if ev[1]>0:X,Y=Y,X
    A,p,e,l,a,D,v=X; B,q,d,m,b,E,w=Y
    x=abs(sum(u.conjugate()*z for u,z in zip(v,w)))**2
    n=abs(ev[1]);g=n*(L-n)
    assert abs(t-(p+q)/2+L*L-g)<1e-10
    low=(m-L-e)*(L+a)/(m*(a-e))+(2+(a-m+e)/L)*g/(m*(a-e))
    hi=(a-L)*(L+m-e)/((a-e)*m)
    assert low-1e-10<=x<=hi+1e-10
    wrong+=abs(t-(p+q)/2+L*L)>1e-4
    tested+=1
assert tested>=100 and wrong>100
print("Noncommuting complex pairs in the target band",tested,"omitted-defect failures",wrong)
omega=exp(2j*pi/3)
base=[]
for i in I:
    for s in I:
        w=[0,0,0]
        w[i]=1/sqrt(2);w[(i+1)%3]=-omega**s/sqrt(2)
        base.append(plus(eye(-1/sqrt(27)),[[w[k]*w[j].conjugate() for j in I] for k in I],6/sqrt(27)))
def distances(b):
    d=[]
    for i,M in enumerate(b):
        for N in b[:i]:
            product=mul(dag(M),N)
            assert abs(sum(product[j][j] for j in I))<1e-11
            for A,B in [(M,N),(dag(M),dag(N))]:
                d.append(max(map(abs,eig(plus(mul(A,dag(A)),mul(B,dag(B)),-1)))))
    return d
d=distances(base)
assert len(d)==72 and max(abs(t-4/sqrt(27)) for t in d)<1e-11
M,N=base[:2]
d=distances([plus(eye(0),plus(M,N,1),1/sqrt(2)),plus(eye(0),plus(M,N,-1),1/sqrt(2))]+base[2:])
assert max(d)-min(d)>.01
print("72 benchmark distances pass; mixing two basis columns breaks equality")
