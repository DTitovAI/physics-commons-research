"""Exact integer and rational checks of both families of upper bounds. No dependencies."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb, factorial
import json
data=json.loads(Path(__file__).with_name('cert.json').read_text())
# Power coefficients from Chebyshev recursion, followed by positivity in Bernstein form.
N=18
T=[[1]+[0]*N,[0,1]+[0]*(N-1)]
while len(T)<=N:
    T.append([2*l-r for l,r in zip([0]+T[-1][:-1],T[-2])])
def bern(f,a,b):
    power=[(b-a)**i*sum(Q(f[j])*comb(j,i)*a**(j-i) for j in range(i,N+1)) for i in range(N+1)]
    return [sum(power[i]*Q(comb(k,i),comb(N,i)) for i in range(k+1)) for k in range(N+1)]
def pos(f,a,b,lev):
    L=min(bern(f,a,b))
    if L>=0: return 1
    assert lev<22, (a,b,L)
    return pos(f,a,(a+b)/2,lev+1)+pos(f,(a+b)/2,b,lev+1)
for m in (3,8,11):
    raw=data['pair'][str(m)]
    c,s,*p=raw
    assert len(p)==N and 0<s<13000000
    c+=1000 # raise by 0.0001
    assert c<6871000
    P=[sum(x*y for x,y in zip([c]+p,col)) for col in zip(*T)]
    B=P[:]
    B[0]-=10**7
    B[1]-=s
    B[2]+=s
    for k,b in enumerate(p,1):
        if (k%m==0 if m!=11 else k>=11): assert b<=0
    norm=sum(max(x,0)*k*k for k,x in enumerate(p,1))
    assert norm<100*10**7
    print('pair',m,'cap',Q(c,10**7),'leaves',pos(P,Q(-1),Q(1),0),pos(B,Q(-1),Q(1),0),'error coefficient',Q(norm,10**7))
# Machin's formula and alternating series for pi.
def atan(x):
    a=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(20))
    return a,a+x**41/41
a,b=atan(Q(1,5));c,d=atan(Q(1,239))
pi=Q(3141592653589793,10**15)
assert pi<16*a-4*d<16*b-4*c<pi+Q(1,10**15)
assert (pi+Q(1,10**15))**2<10
K=40
DEN=10**10
def upper(m,x,j):
    # Fold cos((2*j+x/K)*pi/m) to [0,pi].
    u=2*j*K+x
    y=pi*min(u,2*m*K-u)/(m*K)
    assert 0<=y<=pi
    S=sum((-1)**i*y**(2*i)/factorial(2*i) for i in range(16))
    assert 4**32*10**14<factorial(32)
    # Error of cosine below 1.1e-14. For c-c^2 use 4 times this.
    r=S-S*S+Q(1,10**12)
    return -((-r*DEN)//1)
for m in (5,7):
    l=data['triple'][str(m)]
    assert len(l)==K+1 and min(l)>0 and max(l)<=102300
    assert max(abs(a-b) for a,b in zip(l,l[1:]))*K*m<=9*10**5
    f=[[upper(m,i,j) for j in range(m)] for i in range(K+1)]
    def row(i,a,b):
        L=(l[a]+l[b])*(DEN//200000)
        return sum(max(0,z+L) for z in f[i])-m*69*L//100
    def tri(a,b):
        d=min(a+b,2*K-a-b)
        return row(a,b,d)+row(b,a,d)+row(d,a,b)
    B=max(tri(a,b) for a in range(K+1) for b in range(K+1))
    gap=-(Q(B,DEN)+Q(9*10,8*m*K*K))/(3*m)
    print('triple',m,'nodes',(K+1)**2,'grid upper',Q(B,DEN),'net gap',gap)
    assert gap>Q(1,2000)
print('PASS')
