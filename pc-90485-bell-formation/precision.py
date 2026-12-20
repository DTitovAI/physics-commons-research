"""Scalar rational lower brackets and direct qutrit determinant tests. No QE solver."""
from fractions import Fraction as Q
from math import sqrt, pi
from cmath import exp
from random import Random

def approx(x,m):
    q=1-x
    R=Q(0)
    for j in range(1,m+1):
        a=Q(1,2**j)
        D=x+3*a*q/2
        z=a*q/(2*D)
        assert 0<=z<=Q(1,3) and D>0
        R+=a*x*q/D*sum(z**(2*k)/(2*k+1) for k in range(m))
    U=2*sum(Q(1,(2*k+1)*3**(2*k+1)) for k in range(m))+Q(3,4*(2*m+1)*9**m)
    return R/U

def ln_bounds(x):
    z=(x-1)/(x+1)
    assert 0<=z<=Q(1,3)
    L=2*sum(z**(2*k+1)/(2*k+1) for k in range(22))
    return L,L+2*z**45/(45*(1-z*z))

def independent(x):
    if x==0:return Q(0),Q(0)
    k=0
    while (2<<k)*x<=1:k+=1
    a,b=ln_bounds(1/((1<<k)*x))
    l,u=ln_bounds(Q(2))
    return x*(k+a/u),x*(k+b/l)

def tests():
    count=0
    for x in [Q(i,20) for i in range(21)]+[Q(1,2**j) for j in (7,35,100)]+[1-Q(1,10**17)]:
        lo,hi=independent(x)
        last=Q(0)
        for m in [1,2,3,5,8,12,16]:
            v=approx(x,m)
            assert last<=v<=lo and hi<=v+Q(4,2**m)
            last=v
            count+=1
    print(count,'exact rational tests with independent log enclosures')
    rng=Random(111)
    w=exp(2j*pi/3)
    total=0
    for p in [(1/3,1/3,1/3),(.4,.35,.25),(.6,.3,.1),(.75,.25,0),(1,0,0)]:
        a,b,c=[v**1.5 for v in p]
        D=max(0,a-b-c)
        if a>=b+c:
            angles=(0,pi/3,pi/3)
        else:
            from math import acos
            from cmath import phase
            t=acos((c*c-a*a-b*b)/(2*a*b))
            angles=(0,t/3,phase(-a-b*exp(1j*t))/3)
        for j in range(51):
            z=[sqrt(p[i])*exp(1j*(angles[i] if not j else rng.random()*2*pi)) for i in range(3)]
            A=[[((z[0]+z[2]*w**i if i==k else 0)+(z[1] if i==(k+1)%3 else 0))/sqrt(3) for k in range(3)] for i in range(3)]
            H=[[sum(A[i][k]*A[l][k].conjugate() for k in range(3)) for l in range(3)] for i in range(3)]
            det=sum(H[0][i]*(H[1][(i+1)%3]*H[2][(i+2)%3]-H[1][(i+2)%3]*H[2][(i+1)%3]) for i in range(3))
            assert abs(sum(abs(e)**2 for row in H for e in row)-(2-sum(v*v for v in p))/3)<1e-12
            assert abs(det-abs(sum(v**3 for v in z))**2/27)<1e-12
            assert det.real+1e-12>=D*D/27
            if j==0:assert abs(det-D*D/27)<1e-12
            total+=1
    print(total,'numerical qutrit purity and determinant checks including five proposed minima')
    print('The real algebraic decision algorithm is theoretical and was not run.')

if __name__=='__main__':
    tests()
