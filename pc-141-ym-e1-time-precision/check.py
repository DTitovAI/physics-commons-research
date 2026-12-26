"""Finite checks for the transfer readout. Standard library, assertions enabled."""
from fractions import Fraction as F
from math import ceil, cos, cosh, exp, log, pi, sin, sqrt, comb, floor
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def mul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            z[i+j]+=u*v
    return z

def coeff(d):
    a,b=[1],[-1,2]
    for i in range(2,d+1):
        c=mul([-2,4],b)
        for j,u in enumerate(a):
            c[j]-=u
        a,b=b,c
    return [0]+mul(b,b)

def ev(c,x):
    y=0
    for a in reversed(c):
        y=y*x+a
    return y

for d in range(1,18):
    c=coeff(d)
    assert len(c)==2*d+2 and c[0]==0
    assert abs(ev(c,-1))==sum(map(abs,c))<=6**(2*d)
    assert all(0<=ev(c,F(i,13))<=F(i,13) for i in range(14))
print("exact shifted Chebyshev checks through degree 35")

# Exact moment and score checks with cap log 4 and exp(tau)=9/8.
# exp(H)=4*4^2. A small rational noise lies below (1).
q=2
d=ceil(log(64*16)/(4*sqrt(log(9/8))))
n=2*d+1
eps=F(1,8*6**(2*d))*F(2,9)**n
c=coeff(d)
for base in [(1,F(4,5),F(4,5),F(3,5)),(1,F(1,3)),(1,), (1,F(999,1000))]:
    for scale in [F(1,9),F(1),F(13)]:
        xs=[(x*scale)**q for x in base]
        ys=[a*b for a,b in combinations(xs,2)]
        p=[sum(x**i for x in xs) for i in range(2*n+1)]
        w=[(p[i]**2-p[2*i])/2 for i in range(n+1)]
        assert w==[sum(x**i for x in ys) for i in range(n+1)]
        # Deliberately wrong sign of the subtraction must be detected.
        assert (p[1]**2+p[2])/2!=w[1]
        for kind in [1,-1,0]:
            t=[v*(1+eps*(kind or (-1)**i)) for i,v in enumerate(p)]
            b=[(t[i]**2-t[2*i])/2 for i in range(n+1)]
            def score(s,z):
                return sum(c[i]*s[i]/z**i for i in range(1,n+1))
            s=xs[0]
            assert score(t,s)<128<score(t,s*8/9)
            assert score(b,max(ys+[s*s/4]))<128
            if ys and ys[0]>=s*s/4:assert score(b,ys[0]*8/9)>128
            for i in range(1,n+1):
                assert abs(w[i]-b[i])<=2*eps*16*s**(2*i)
print("36 rational trials including scale changes, multiplicity, rank one, cap and noisy cancellation")

# Evaluate a score crossing in the bracket supplied by the known test spectrum.
# The theorem itself uses the last strict crossing, and needs no spectral data.
def crossing(v,x):
    lo,hi=x*8/9,x
    for _ in range(36):
        z=(lo+hi)/2
        if ev([c[i]*v[i] for i in range(n+1)],1/z)>128:
            lo=z
        else:
            hi=z
    return (lo+hi)/2

xs=[F(1),F(4,5)**2,F(1,2)**2]
p=[sum(x**i for x in xs) for i in range(2*n+1)]
w=[(p[i]**2-p[2*i])/2 for i in range(n+1)]
h=2*log(crossing(p,1))-log(crossing(w,xs[1]))
a,b=(h-log(9/8))/2,(h+2*log(9/8))/2
assert a<log(5/4)<b
print("test bracket",round(a,7),round(b,7),"true",round(log(5/4),7))

# Non-asymptotic arithmetic for an exact short-period matching construction.
for l in (2,5,12,24):
    delta=1/256
    v=l*sqrt(28*delta)
    J=ceil(16*l*l*exp(v))
    g=[(i+.5)*pi/l for i in range(l)]
    r=[0.]*l
    for iteration in range(16):
        u=[]
        for j in range(1,l+1):
            y=sum((cos(j*(t+a))-cos(j*t)+j*a*sin(j*t))/j for t,a in zip(g,r))
            u.append((cosh(j*v/l)-1)/(j*J)+y)
        r=[sum(sin(j*t)*u[j-1]*(2 if j<l else 1)/l for j in range(1,l+1)) for t in g]
        assert max(map(abs,r))<=1/(4*l*l)
    star=cosh(v/l)
    def A(x):return (2+x)/((2+star)*exp(delta))
    X,Y=[A(cos(t)) for t in g],[A(cos(t+a)) for t,a in zip(g,r)]
    for j in range(1,l+1):
        e=J*sum(y**j-x**j for x,y in zip(X,Y))+A(star)**j-A(1)**j
        assert abs(e)/(l*J+2)<2e-14
    assert log(A(star)/A(1))>=4*delta
    for j in [l+1,l+5,2*l,4*l]:
        tail=F(sum(comb(2*j,i) for i in range(2*j+1) if abs(i-j)>l),4**j)
        assert float(tail)<=2*exp(-l*l/j)
print("floating matching spectra for orders 2,5,12,24 and exact binomial tails")

# Nonempty simultaneous regime. Ranges below count steps and log precision only.
B,delta=200,1e-12
ell=floor(B/(2*sqrt(28*delta)))
assert log(20*ell**3)<=B/2
for L in [4*10**9,10**10,10**11]:
    assert 16*B/sqrt(delta)<=L<=min(B/delta,ell**2/(2*(B+log(2))))
    q=2*floor((L*sqrt(delta)/(8*B))**2/2)
    tau=q*delta/3
    d=ceil((2*B+1+log(16))/(4*sqrt(tau)))
    cost=log(8)+2*d*log(6)+(2*d+1)*(1+tau)
    assert 2*q*(2*d+1)<=L and cost<=192*B*B/(delta*L)
    assert cost>ell**2/(2*L)>=B*B/(896*delta*L)
    print("L, stride, necessary and sufficient log precisions",L,q,round(ell**2/(2*L),2),round(cost,2))
