"""Exact rational enclosures for the rank-one entropy comparison. Python 3.10+."""
from fractions import Fraction as Q
from math import factorial as fac, isqrt

def up(x, d=10**8):
    return Q(-(-x*d//1),d)
def root(x, d=10**8):
    return Q(isqrt(x.numerator*d*d//x.denominator)+1,d)
def atan_iv(m):
    s=sum(Q((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(22))
    return s,s+Q(1,45*m**45)
p,q=atan_iv(5)
u,v=atan_iv(239)
lo,hi=Q(6366197723675813430,10**19),Q(6366197723675813431,10**19)
assert lo<2/(16*q-4*u)<2/(16*p-4*v)<hi
b=hi**2
s=Q(109,100)
d0=sum(b**i/((i+1)*(2*i+1)) for i in range(12))+b**12/(1-b)
assert d0<s
size=sum(c*root(s**n/fac(n)) for c,n in zip([1,Q(1,3),Q(2,15),Q(17,315),Q(62,2835)],range(1,10,2)))
size+=root(s**11/fac(11))/(1-s/12)
assert size**2<Q(3,2)
print('D0 < 1.09 and norm(T)^2 < 1.5 on D <= D0')

# Average of the scalar Fenchel curvature allowance.
# For the positive shift bound psi'' at q. For the negative one
# split the segment into halves with integral weights 3/8 and 1/8.
def cur(w):
    r=1+w*w
    a=Q(isqrt(r.numerator*10**16//r.denominator),10**8)
    return 1/(a*(1+a))
M=640
gain=0
for i in range(M):
    l,h=lo*i/M,hi*(i+1)/M
    ql,qh=2/(1-l*l),2/(1-h*h)
    cost=(h*qh)**2*(4*cur(l*ql)+3*cur(l*ql*(1-h/2))+cur(l*ql*(1-h)))/16
    gain+=l*l*ql-up(cost)
assert gain/M>Q(22,100)
print('mean scalar gain > 0.22')

# Coefficients of atan(z)/(1-t atan(z)), powers in t.
K=20
polys=[[Q(0)] for _ in range(K)]
for n in range(1,K):
    polys[n]=[Q(0)]*n
    for j in range(1,n+1,2):
        a=Q((-1)**(j//2),j)
        if j==n:polys[n][0]+=a
        else:
            for k,c in enumerate(polys[n-j]):polys[n][k+1]+=a*c
def avg(n,weight,extra):
    ans=err=0
    for k,c in enumerate(polys[n]):
        if not c:continue
        j=k+extra
        assert j%2==0
        for i in range(48 if weight else 1):
            p=j+2*i
            ans+=2*c*hi**p/(p+1)
            err+=2*abs(c)*(hi-lo)
        if weight:err+=2*abs(c)*hi**(j+96)/(1-b)
    return up(abs(ans)+err,10**5),ans,err
alpha={n:avg(n,True,int(n%2==0))[0] for n in range(3,K)}
beta={n:avg(n,False,0)[0] for n in range(3,K,2)}
a,mid,err=avg(3,True,0)
assert mid+err<0 and a<Q(426,1000)
print('scalar coefficients, in units of 1e-5:',*[int(v*10**5) for v in alpha.values()])
print('residual coefficients, odd only:',*[int(v*10**5) for v in beta.values()])

# For n>=20 use |a_n| <= 4(5/4)^n. Normalize by x.
R=Q(5,4)
def mass(n):return root(Q(3,2)**n/fac(n),10**18)
split=Q(7,20)
def tail(n):
    p=4*R**n
    small=5*split**(n-5)
    large=mass(n)/split**4
    return p*(4*(small+large)+2*mass(n-1))
assert R*split<=Q(1,2) and R*R*Q(3,2)/K<=Q(1,4)
assert 2*tail(K)<Q(1,100)
print('tail after degree 19 < 0.01 x')

def envelope(l,h):
    # l <= tau <= h, |c|/tau <= r.
    r=root((2+l*l)/(1+2*l*l))
    assert r<Q(3,2)
    S=1+h**4
    P=[Q(1),r]
    for j in range(2,K):
        P.append(up((r*P[-1]+sum(h**m*P[j-m] for m in range(2,j+1)))/j))
    bound=alpha[3]/2+Q(1,100)
    for n in range(4,K):
        a=h**(n-5+int(n%2==0))*P[n-1]
        if l:a=min(a,root(S**n/fac(n))/l**4*(h if n%2==0 else 1))
        bound+=alpha[n]*a*(r if n%2==0 else 1)
    for n,weight in beta.items():
        bound+=weight*root(S**(n-1)/(2*fac(n-1)))
    return up(bound)
assert Q(85,100)**4>Q(1,2)
worst=max(envelope(Q(i,100),Q(i+1,100)) for i in range(85))
print('total charge per x <=',worst)
assert worst<Q(875,1000)
