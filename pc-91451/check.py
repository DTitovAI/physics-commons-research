"""Exact finite part of the proof. Run with Python 3.9+ and C++17 available."""
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import check_output, run
from math import comb
import sys

if not __debug__:
    raise RuntimeError("enable assertions")

# Fixed-point boxes in the basis 1, i sqrt(11/20).
S = 10**42
def interval(q):
    t = Q(q)*S
    return (t.numerator//t.denominator, -((-t.numerator)//t.denominator))
def add(a,b):
    return a[0]+b[0],a[1]+b[1]
def neg(a):
    return -a[1],-a[0]
def mul(a,b):
    z=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return min(z)//S,-((-max(z))//S)
def plus(a,b):
    return add(a[0],b[0]),add(a[1],b[1])
def minus(a,b):
    return add(a[0],neg(b[0])),add(a[1],neg(b[1]))
def scale(a,k):
    return mul(a[0],k),mul(a[1],k)
tau2=interval(Q(11,20))
def times(a,b):
    return (add(mul(a[0],b[0]),neg(mul(tau2,mul(a[1],b[1])))),
            add(mul(a[1],b[0]),mul(a[0],b[1])))
def zz(x=0,y=0):
    return interval(x),interval(y)
def inv(x,y=1):
    d=Q(x)**2+Q(11,20)*y*y
    return zz(x/d,-y/d)
def s(a):
    return zz(Q(2*a-1,2),1)
def recip(a):
    return inv(Q(2*a-1,2))
def upper_sq(z):
    x,y=(max(map(abs,t)) for t in z)
    return Q(20*x*x+11*y*y,20*S*S)
def weights(j):
    return Q(15,(j+1)*(j+3)*(j+5)) if not j%2 else Q(0)
c=Q(4,5)
W=[interval(c*weights(j)) for j in range(601)]
A=[interval(c*(j+1)*weights(j)) for j in range(601)]
H,P,T={0:zz(1)},{},{}
for a in range(0,601,2):
    for X in (H,P,T):
        if X is H and a==0:
            continue
        n=a-(X is not H)
        v=times(times(s(n),s(n-1)),X.get(n-2,zz()))
        for j in range(2,a+1,2):
            v=minus(v,scale(X[n-j],W[j]))
        if X is not H:
            src=zz()
            for j in range(0,a+1,2):
                src=plus(src,scale(times(H[a-j],recip(a-j-(X is P))),A[j]))
            v=plus(v,times(src,recip(a+(X is T))))
        X[n]=times(v,inv(n*n,2*n))
    h,p,t=times(s(a+1),H[a]),times(s(a),P[a-1]),times(s(a),T[a-1])
    for x,lim in zip([h,p,t],[Q(7,10),Q(3,10),Q(34,100)]):
        assert upper_sq(x)<(1 if a<100 else lim*lim)

# Simple rational centres in the same quadratic field.
h0=zz(Q(22458,100000),Q(83932,100000))
p0=zz(Q(-33188,100000),Q(-31446,100000))
t0=zz(Q(35327,100000),Q(-3909,10000))
assert Q(66,100)**2<upper_sq(h0)<Q(67,100)**2
for x,target in [(h,h0),(p,times(h0,p0)),(t,times(h0,t0))]:
    assert upper_sq(minus(x,target)) < Q(1,10000)**2
assert upper_sq(p0)<Q(41,100)**2 and upper_sq(t0)<Q(46,100)**2
assert Q(56,1000)**2 < Q(11,20)*Q(39090-31446,100000)**2 < Q(57,1000)**2
print("Outward integer enclosures for all three recurrences through index 600 passed")
odd_tail=sum(c/(c+(j-2)*(j-3)) for j in range(5,30,2))+c/Q(27)
assert odd_tail<Q(1,4)
print("Odd Laurent tail < 1/4")
# Test the elementary one-variable bound by replacing 2+5m/7 by 24/7.
def upper(x):
    return 1+x/7-5*x*x/28+(Q(3,16)*Q(24,7)-Q(1,4))*(x-1)*(2-x)
vertex=Q(1,2)+(upper(Q(1))-upper(Q(0)))/(2*(2*upper(Q(1))-upper(Q(2))-upper(Q(0))))
assert upper(vertex)<1+Q(1,100)
assert (1-c/9)/6>(1+Q(1,100))/(6+c)
print("Inner particular bound < 1.01/(6+c) < regular lower bound")
here=Path(__file__).resolve().parent
with TemporaryDirectory() as tmp:
    exe=Path(tmp)/"finite"
    run(["c++","-std=c++17","-O3",str(here/"finite.cpp"),"-o",str(exe)],check=True)
    output=check_output([str(exe)],text=True)
    print(output,end="")
# Independent check from the raw, unscaled memory expansion (6).
# No gamma rescaling, reflected vector, (8)-(12), or triangular convolution.
mod=1000081
def ratio(a,b):
    return a*pow(b,-1,mod)%mod
def kernel(s0,p,j):
    denom=(p+1)*(p+3)*(p+5)
    for v in range(-j,p+1):
        if v:
            denom=denom*(s0+v)%mod
    return ratio(12*(-1)**j*comb(p+j,p),denom)
def raw(lam,steps):
    m=sum(steps)
    d={(0,0):1}
    for k in range(len(steps)+1):
        j=sum(steps[:k])
        for i in range(0,m+1,2):
            if i==j==0:
                continue
            total=-d.get((i-2,k),0)
            for p in range(2,i+1,2):
                total+=kernel(lam+i-p-j,p,0)*d[i-p,k]
            if k:
                a=steps[k-1]
                for p in range(0,i+1,2):
                    total+=kernel(lam+i-p-j+a,p,a)*d[i-p,k-1]
            if i==j:
                assert i==m
                return total%mod
            d[i,k]=ratio(-total,(i-j)*(i-j+2*lam+1))
    raise AssertionError("missing final site")
seen=[]
for line in output.splitlines():
    if line.startswith("sample "):
        m,a,b,a1,b1=map(int,line.split()[1:])
        seen.append(m)
        for lam,aa,bb in [(584693,a,b),(mod-1-584693,a1,b1)]:
            assert raw(lam,[m])==aa,(m,lam,aa,raw(lam,[m]))
            r1,r2=raw(lam,[1,m-1]),raw(lam,[m-1,1])
            assert (r1+r2)%mod==bb,(m,lam,bb,r1,r2)
            if m==2:
                assert ratio(bb,2)==r1!=bb
assert seen==list(range(2,21,2))
print("Unscaled direct expansion agrees for both roots and both columns through order 20")
