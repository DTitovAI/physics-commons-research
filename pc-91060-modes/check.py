"""Finite exact identities and a numerical contour diagnostic. No external packages."""
from fractions import Fraction as Q
from math import comb, exp, pi, log, cos, sin, tanh
import cmath
from itertools import combinations
assert __debug__

def mul(a,b):
    c=[Q(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            c[i+j]+=u*v
    return c

def ev(a,x):
    s=Q(0)
    for v in reversed(a):
        s=v+x*s
    return s

def reverse(a):
    a=a[:]
    d=[]
    for n in range(len(a)-1,0,-1):
        w=a[-1]
        assert abs(w)<1 and a[0]==1
        d.append(w)
        a=[(x-w*y)/(1-w*w) for x,y in zip(a,a[::-1])][:-1]
    assert a==[Q(1)]
    return d

def example(F,r,pad):
    # r=exp(-Delta). A has the prescribed roots, with optional zero high coefficients.
    a=[Q(1)]
    for f in F:
        a=mul(a,[1,-r**(2*f)])
    a += [Q(0)]*pad
    d=reverse(a)
    k=[Q(1)]
    for w in d:
        k.append(k[-1]*(1-w)/(1+w))
    for j in list(F)+[Q(1,2),Q(3,2)]:
        q=r**(2*j)
        assert q.denominator>0
        u,v=Q(1),Q(0)
        # Direct transfer with the scalar exp(j Delta) removed in each layer.
        for t in reversed(k[1:]):
            u,v=((1+q)*u+(1-q)*v/t)/2, ((1-q)*t*u+(1+q)*v)/2
        assert (u+v)*ev(a,1)==ev(a,q)
        assert (u-v)*ev(a,1)==ev(a[::-1],q)
        assert (u==v)==(j in F)
    # E'(0) in units of Delta
    assert sum(k[1:])==len(d)-2*sum(i*x for i,x in enumerate(a))/ev(a,1)
    return len(d)

cost=Q(0)
for j in range(1,101):
    s=sum(Q((-1)**(i-1)*i*comb(2*j,j+i),comb(2*j,j)) for i in range(1,j+1))
    assert s==Q(j,2*(2*j-1))
    cost+=Q(1,j)-s/(j*j)
    assert cost==2*sum(Q(1,i) for i in range(1,j+1))-sum(Q(1,i) for i in range(1,2*j+1))
print("exact consecutive cost identities:", j)
count=layers=0
for size in range(1,5):
    for F in combinations([1,2,3,5,9,17],size):
        for pad in [0,1]:
            layers+=example(F,Q(2,3),pad)
            count+=1
print("exact transfer stacks:",count,"total layers:",layers)

count=0
for K in range(2,10):
    S=(K+Q(1,K))/2
    for t in range(1,160):
        k=Q(t,20)
        if not Q(1,K)<k<K:
            continue
        h=(k+1/k)/(2*S)
        f=(k/h-Q(1,K))/(K-Q(1,K))
        assert 0<f<1
        assert h*(f*K+(1-f)/K)==k
        assert h*(f/K+(1-f)*K)==1/k
        count+=1
print("exact complementary layer averages:", count)

# The slope formula on the displaced contour, including its imaginary part.
# Use three very different distributions. All bounds here are numerical tests only.
for J in [list(range(25,121)),[25,37,69,1003],[24.5,32.5,51,120,511,4096]]:
    step=0.02/max(J)
    s=6.
    radii=[exp(-2*step*(j-0.25)) for j in J]
    rho=exp(2*s*step)
    max_err=0.
    variation=0.
    prevG=None
    for k in range(401):
        theta=pi*(k/400.)**3
        z=rho*cmath.exp(1j*theta)
        G=sum(z/(z-a)+a*z/(1-a*z) for a in radii)
        split=sum(1/(1-a/z)+1/(1-a*z)-1 for a in radii)
        err=abs(G-split)/(1+abs(G))
        max_err=max(err,max_err)
        if prevG is not None:
            assert G.real<=prevG.real+1e-9
            variation+=2*abs(G.imag-prevG.imag)
        else:
            assert abs(step*G.real-step*sum(1/tanh((j-.25-s)*step)+1/tanh((j-.25+s)*step) for j in J)/2)<1e-10
        prevG=G
    assert max_err<1e-8 and 0<variation*24*step/s<50
    print("contour |J|=%d max=%g: slope checks passed, normalized sampled variation %.5f"%
          (len(J),max(J),variation*24*step/s))

# A finite low-tail test independent of a frequency grid.
# Direct power series of B versus projection of the coordinate at M.
J=[7,8.5,13,43]
step=.014
M=18
a=[exp(-2*step*(j-.25)) for j in J]
beta=[1.]+[0.]*M
for v in a:
    b=[-v*beta[0]]
    for l in range(1,M+1):
        b.append(v*b[-1]+beta[l-1]-v*beta[l])
    beta=b
G=[[1/(1-v*w) for w in a]+[v**M] for v in a]
for i in range(len(a)):
    G[i]=[x/G[i][i] for x in G[i]]
    for j in range(len(a)):
        if i!=j:
            G[j]=[x-G[j][i]*y for x,y in zip(G[j],G[i])]
proj=sum(v**M*row[-1] for v,row in zip(a,G))
tail=1-sum(x*x for x in beta)
assert 0<proj<1 and abs(proj-tail)<1e-10
print("projection and coefficient tail agree to 1e-10:",format(tail,'.8f'))
