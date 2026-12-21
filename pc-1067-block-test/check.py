"""Independent small spin-basis and finite-witness checks. Pure Python."""
import math
from fractions import Fraction as F
from collections import defaultdict

# Five cells -2 through 2. Work directly with spin flips for the Hamiltonian.
L=5
def a(j): return 2*(j+2)
def b(j): return a(j)+1
def n(x,k): return (x>>k)&1
def Z(x,k): return 1-2*n(x,k)
def flip(x,k,l):
    return x^(1<<k)^(1<<l)

def H(x,U):
    yield x,3*sum(n(x,b(j)) for j in range(-2,3))
    for j in range(-2,3):
        k=j+1 if j<2 else -2
        if n(x,b(j))!=n(x,b(k)):
            yield flip(x,b(j),b(k)),U[j]*Z(x,a(k))

def O(x,j,U):
    c,d=a(0),b(j)
    if n(x,c) or not n(x,d): return
    # Product string is strictly between the two spin endpoints.
    sign=math.prod(Z(x,i) for i in range(min(c,d)+1,max(c,d)))
    sign*=math.prod(U[i] for i in range(min(0,j),max(0,j)))
    yield flip(x,c,d),sign

cases=0
for mask in range(1<<L):
    U={j:Z(mask,j+2) for j in range(-2,3)}
    for x in range(1<<(2*L)):
        hx=list(H(x,U))
        for j in (-1,0,1):
            diff=defaultdict(int)
            for y,s in O(x,j,U):
                for v,q in H(y,U): diff[v]+=s*q
            for y,q in hx:
                for v,s in O(y,j,U): diff[v]-=s*q
            for k,weight in ((j,3),(j-1,1),(j+1,1)):
                for v,s in O(x,k,U): diff[v]+=weight*s
            assert not any(diff.values()),(mask,x,j)
            cases+=1
print('Spin commutator columns, every five-link configuration:',cases)
assert cases==98304

# Check the witness derivative and sign on a vector with nonzero boundary forcing.
R,T,N=6,1,512
m=2*R+1
zall=[complex((j*j+1)%7-2, (3*j)%5-2) for j in range(m+2)]
zall=[x/math.sqrt(sum(abs(y)**2 for y in zall)) for x in zall]
z=zall[1:-1]
dz=[-1j*(zall[j]+3*zall[j+1]+zall[j+2]) for j in range(m)]
def orbit(s):
    term=[complex(i==R) for i in range(m)]
    val=term[:]
    for nstep in range(1,32):
        p=[0]+term+[0]
        term=[1j*s*(p[j]+p[j+2])/nstep for j in range(m)]
        val=[v+y for v,y in zip(val,term)]
    return val
def ip(v,w):return sum(y.conjugate()*x for y,x in zip(v,w))
der=avg=leak=0
for k in range(N+1):
    s=k*T/N
    v=orbit(s)
    assert abs(ip(v,v)-1)<1e-12
    factor=(1 if k in (0,N) else 2 if k%2==0 else 4)*T/(3*N)
    amp=ip(v,z)
    der+=factor*(1-s/T)*8*(amp.conjugate()*ip(v,dz)).real
    leak+=factor*(1-s/T)*8*(amp.conjugate()*(-1j)*(v[0].conjugate()*zall[0]+v[-1].conjugate()*zall[-1])).real
    avg+=factor*4*abs(amp)**2/T
err=der+4*abs(z[R])**2-avg
assert abs(err-leak)<1e-9 and abs(leak)>1e-8
assert abs(err)<4*T*(2*T)**R/math.factorial(R)/(1-2*T/(R+1))
print('Driven boundary term and integral identity: Simpson residual below 1e-9.')
assert 2*math.sqrt(2)+4/(1-1/math.sqrt(2))<18
# Independent rational slack for an actual sufficient tolerance, deliberately coarse.
tau=10**14
r=16*tau
assert F(2*3*tau,r)<=F(1,2) and 1-F(2*tau,r+1)>F(1,2)
tail=F(2,2**200)
assert r>=200
bound=F(72,10**7)+(16+4*tau)*tail
assert 4*bound+F(4*tau,10**19)<F(1,10)**2*F(1,100)
print('Example: tolerance 1/10, bad fraction 1/100, tau=10^14, R=16 tau, T>=10^19.')
