"""Checks using full basis permutations of the local SWAP gates and phases.
Python standard library. The circuit is monomial, so one basis input needs no
dense state vector. The schedule below is fixed across all observation times.
"""
from math import pi,sin,cos,sinh,cosh,tanh,asin,sqrt,exp
from random import Random
from cmath import exp as phase
assert __debug__
rng=Random(318114454)
N=30
S,F,D,B,C=range(5)
index=lambda x,i:5*(x%N)+i
data={(x,t):rng.random()*4 for t in range(1,7) for x in range(1,2*t)}
data[1,1]=4
data[5,4]=0
def angles(y,j):
    if y<1 or y+j>6:return (0.,0.)
    def a(x):return asin(sqrt(data[x,y+j]/4))/2
    return (a(y+2*j),a(y) if j else 0.)
def swaps(i,k):
    return [(index(x,i),index(x,k)) for x in range(N)]+[(index(x,k),index(x-1,i)) for x in range(N)]
ops=swaps(S,B)+2*swaps(F,C)
def move(bits,inv):
    for a,b in (reversed(ops) if inv else ops):
        bits[a],bits[b]=bits[b],bits[a]
def diag(bits,j):
    total=0.
    for y in range(1,7):
        f,d=angles(y,j)
        total+=bits[index(y,S)]*(bits[index(y,F)]*f+bits[index(y,D)]*d)
    return total
def evolved_w(bits,t):
    bits=bits[:]
    phi=0.
    for j in range(t):
        phi+=diag(bits,j)
        move(bits,False)
    bits[index(0,S)]*=-1
    for j in reversed(range(t)):
        move(bits,True)
        phi-=diag(bits,j)
    return bits,phase(1j*phi)
def v(bits,x):
    b=bits[:]
    b[index(x,F)]*=-1
    b[index(x,D)]*=-1
    return b
worst=0.
tests=0
for t in range(1,7):
    for x in range(1,2*t+2):
        for _ in range(6):
            b=[rng.choice((-1,1)) for _ in range(5*N)]
            a,wa=evolved_w(v(b,x),t)
            c,wc=evolved_w(b,t)
            assert a==v(c,x)
            actual=abs(wa-wc)**2
            worst=max(worst,abs(actual-data.get((x,t),0.)))
            tests+=1
assert worst<2e-12
print("individual commutator checks",tests,"max error < 2e-12")
# Grid test of the two extrema and a non-negligible wrong maximum.
for q in (.2,.5,1.,1.4):
    u=q/2
    f=lambda y:2*(4*sinh(u)*cos(y)/3-sinh(2*u)*cos(2*y)/6)
    trial=max(f(i*pi/50000) for i in range(50001))
    exact=4*tanh(u)/3+sinh(2*u)/3
    assert abs(trial-exact)<4e-9
    assert exact>f(0)
print("complex band maxima checked")
from fractions import Fraction as R
def mul(x,y):return [sum(x[j]*y[i-j] for j in range(i+1)) for i in range(6)]
from math import factorial
def sh(c):return [R(c**i,factorial(i)) if i%2 else 0 for i in range(6)]
ch=[R(1,factorial(i)) if not i%2 else 0 for i in range(6)]
# Multiply desired second expansion (in u) by cosh u to avoid division.
assert mul([0,2,0,0,0,R(4,15)],ch)==[R(4,3)*x+R(1,3)*y for x,y in zip(sh(1),mul(sh(2),ch))]
assert 2*sh(1)[3]/8==R(1,24) and R(4,15)/32==R(1,120)
print("exact nonlinear terms q^3/24 and q^5/120")
# One missing site at the maximizer leaves the best tilt almost intact.
n=10000
cost=[(i/n)**2 for i in range(n)]
for j in (1,2,3,4):
    c=n//(2**j);m=c/n;q=2*m
    # Make a single macroscopic hole with double rate at that displacement.
    pert=cost[:];pert[c]*=2
    best=max(q*i/n-v for i,v in enumerate(pert))
    prefix=0.;low=0.
    for i,val in enumerate(pert):
        prefix=max(prefix,val)
        low=max(low,q*i/n-prefix)
    assert abs(best-m*m)<2e-8
    # A prefix can stop just before the bad point. Test instead farther away.
    q=2.4*m;expected=(q/2)**2
    prefix=0.;low=0.
    for i,val in enumerate(pert):
        prefix=max(prefix,val)
        low=max(low,q*i/n-prefix)
    assert low<.99*expected
print("pressure separation checked at four offsets")
