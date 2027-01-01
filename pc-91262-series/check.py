"""Exact arithmetic for the rational series and small independent checks.

Run without arguments for checks. coefficient(k) is the finite rule in the
paper. It is intentionally not run in the checks because of its huge cost.
A Gaussian integer is a pair of Python integers.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial
from random import Random

zero, one = (0, 0), (1, 0)

def add(*xs):
    return sum(x for x, y in xs), sum(y for x, y in xs)

def conj(a):
    return (a[0], -a[1])

def mul(a, b):
    x,y=a
    z,w=b
    return x*z-y*w, y*z+x*w

def scale(a,s):
    return a[0]*s, a[1]*s

def sq(a):
    return a[0]**2+a[1]**2

def phi(a,b):
    r,i=mul(a,conj(b))
    d=sq(a)+sq(b)+r
    assert d>=0
    return F(2*i*i,d) if d else F(0)

def amps(u,v,w):
    def f(i,j):
        return add(mul(v[i],w[j]),mul(v[j],w[i]))
    return mul(u[0],f(1,2)),add(mul(u[1],f(0,2)),mul(u[2],f(0,1)))

def score(A,B,d):
    return sum(phi(*amps(u,v,w)) for R,S in ((A,B),(B,A))
               for u,v,w in product(R,S,S))/ (8*d**6)

def contraction(A,d):
    r=[[add(*[mul(conj(u[i]),u[j]) for u in A]) for j in range(3)] for i in range(3)]
    h=[d*d-r[j][j][0] for j in range(3)]
    if min(h)<0 or any(h[i]*h[j]<sq(r[i][j]) for i,j in combinations(range(3),2)):
        return False
    x,y,z=r[0][1],r[1][2],r[2][0]
    det=h[0]*h[1]*h[2]-2*mul(mul(x,y),z)[0]-h[0]*sq(y)-h[1]*sq(z)-h[2]*sq(x)
    return det>=0

def arrays(m,Q,d):
    for digits in product(range(-Q,Q+1),repeat=6*m):
        A=tuple(tuple(digits[j:j+2] for j in range(i,i+6,2)) for i in range(0,6*m,6))
        if contraction(A,d):
            yield A

def best(m,Q,d):
    ans=F(-1)
    for A in arrays(m,Q,d):
        for B in arrays(m,Q,d):
            x=score(A,B,d)
            if x>ans:
                ans, winner=x,(A,B)
    return ans, winner

def coefficient(k):
    assert isinstance(k,int) and k>0
    Q=8*k**8
    return best(36*k**4,Q,Q+8*k*k)

def partial_sum(j):
    # value, error, and the integer matrices and common divisor to complete
    assert isinstance(j,int) and j>=0
    retained=F(-1)
    for i in range(j+1):
        k=8*2**i
        a,AB=coefficient(k)
        if a>retained:
            retained=a
            circuit=(*AB,8*k**8+8*k**2)
    return retained,F(984,k**6),circuit

def fock(A,B,d):
    # Independent creation-operator polynomial expansion, no ordered triples
    n,m=len(A),len(B)
    accum=[]
    for stellar in (0,1):
        poly={(0,)*(n+m):one}
        for c in range(3):
            new={}
            for z,amp in poly.items():
                for i,u in enumerate(A+B):
                    if c==0 and (i>=n)!=stellar:
                        continue
                    key=z[:i]+(z[i]+1,)+z[i+1:]
                    new[key]=add(new.get(key,zero),mul(amp,u[c]))
            poly=new
        accum.append(poly)
    ans=F(0)
    norms=[F(0),F(0)]
    for z in set(accum[0])|set(accum[1]):
        a,b=(p.get(z,zero) for p in accum)
        wt=F(1,4*d**6)
        for x in z:
            wt*=factorial(x)
        ans+=wt*phi(a,b)
        norms[0]+=wt*sq(a)
        norms[1]+=wt*sq(b)
    return ans,norms

def identity(A):
    return [[add(*[mul(conj(u[i]),u[j]) for u in A]) for j in range(3)] for i in range(3)]

def optical(m,rng):
    # Gaussian integer unitary layers divided by 5, with vacuum rows
    A=[tuple(one if i==j else zero for j in range(3)) for i in range(m)]
    for s in range(6):
        i,j=rng.sample(range(m),2)
        a,b=A[i],A[j]
        phase=rng.choice([one,(-1,0),(0,1),(0,-1)])
        A=[tuple(scale(x,5) for x in row) for row in A]
        A[i]=tuple(add(scale(x,3),scale(mul(phase,y),4)) for x,y in zip(a,b))
        A[j]=tuple(add(scale(y,3),scale(mul(conj(phase),x),-4)) for x,y in zip(a,b))
    return tuple(A)

def verify():
    rng=Random(91262)
    assert best(1,1,1)[0]==0
    assert not contraction(((one,one,one),),1)
    assert not contraction(((one,one,one),(one,one,one)),2)
    assert contraction(((one,one,one),),2)
    assert phi(zero,zero)==0
    d=5**6
    ok=0
    for rep in range(32):
        A,B=(optical(rng.randint(3,6),rng) for i in range(2))
        for C in (A,B):
            assert contraction(C,d)
            assert identity(C)==[[(d*d if i==j else 0,0) for j in range(3)] for i in range(3)]
        for C,E in [(A,B),(A[:-1],B),(A,B[:-1])]:
            y,norms=fock(C,E,d)
            assert y==score(C,E,d)
            if (C,E)==(A,B):
                assert norms==[1,1]
            assert max(norms)<=1
            ok+=1
        # Replace one port by two proportional ones in the ratio 3:4
        A2=tuple(tuple(scale(x,5) for x in a) for a in A[1:])+tuple(
           tuple(scale(x,s) for x in A[0]) for s in [3,4])
        B2=tuple(tuple(scale(x,5) for x in b) for b in B)
        assert score(A2,B2,5*d)==score(A,B,d)
    print(ok,'independent Fock comparisons and 32 port-splitting identities passed.')
    # Verify (5) for integer amplitude pairs, allowing simultaneous zeros.
    def rand():
        return tuple(rng.randrange(-7,8) for _ in range(2))
    for i in range(3000):
        a,b= (rand(),rand()) if i%7 else (zero,zero)
        c,e= (rand(),rand()) if i%11 else (zero,zero)
        x,y=mul(c,conj(e))
        t=F(2*y,sq(c)+sq(e)+x) if sq(c)+sq(e) else F(0)
        r,s=mul(a,conj(b))
        rem=phi(a,b)-2*t*s+t*t*F(sq(a)+sq(b)+r,2)
        assert 0<=rem<=4*(sq(add(a,scale(c,-1)))+sq(add(b,scale(e,-1))))
    print('3000 exact quadratic-remainder tests passed, including dark events.')
    print('Small enumeration and Gram tests passed. No full coefficient enumerated.')

if __name__=='__main__':
    verify()
