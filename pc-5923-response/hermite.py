"""Collisionless angular limit. Exact rational Lyapunov solve plus an infinite-tail bound."""
from fractions import Fraction as F
from math import factorial, isqrt
from itertools import combinations_with_replacement

assert __debug__

def solve(A):
    """Gaussian elimination and substitution with rational entries."""
    n=len(A)
    for i in range(n):
        j=next(j for j in range(i,n) if A[j][i])
        A[i],A[j]=A[j],A[i]
        p=A[i][i]
        for h in range(i,n+1):
            A[i][h]/=p
        for j in range(i+1,n):
            if not A[j][i]:
                continue
            p=A[j][i]
            for h in range(i,n+1):
                A[j][h]-=p*A[i][h]
    x=[F()]*n
    for i in reversed(range(n)):
        x[i]=A[i][-1]-sum(A[i][j]*x[j] for j in range(i+1,n))
    return x

def impulse(N,k,r,w):
    """Here k includes the thermal speed. z is the last coordinate."""
    assert N>=2 and k>=0 and r>0 and w>0
    z=N+1
    ix=range(z+1)
    A=[[F() for j in ix] for i in ix]
    for n in range(1,N+1):
        A[n][n-1]=k
        A[n-1][n]=-k*n
    A[1][z]=w
    A[z][1]=-w
    weight=[factorial(n) for n in range(z)]+[1]
    assert all(weight[i]*A[i][j]+weight[j]*A[j][i]==0 for i in ix for j in ix)
    pairs=list(combinations_with_replacement(ix,2))
    ids={p:i for i,p in enumerate(pairs)}
    def index(i,j):
        return ids[min(i,j),max(i,j)]
    eq=[]
    for i,j in pairs:
        row=[F()]*(len(pairs)+1)
        row[index(i,j)]=2*r
        for l in ix:
            row[index(l,j)]-=A[i][l]
            row[index(i,l)]-=A[j][l]
        row[-1]=2*r*(i==j==1)
        eq.append(row)
    x=solve([row[:] for row in eq])
    assert all(sum(a*b for a,b in zip(row,x))==row[-1] for row in eq)
    assert sum(weight[i]*x[index(i,i)] for i in ix)==1
    est=x[index(z,z)]
    assert 0<=est<=1
    # Squared error in the weighted time norm, then outward rounding.
    d2=4*(k/r)**(2*N)*factorial(N+1)*factorial(2*N)/factorial(N)**2
    scale=10**20
    d=F(isqrt((d2.numerator*scale**2)//d2.denominator)+1,scale) if d2 else F()
    assert d*d>=d2
    return est-2*d, est+2*d

def show(interval):
    a,b=interval
    s=10**10
    left,right=a*s//1,-((-b*s)//1)
    assert F(left,s)<=a<=b<=F(right,s) and 0<=left<=right<s
    return f"[0.{left:010d}, 0.{right:010d}]"

def main():
    r=F(1,10)
    w=F(1)
    sharp=w*w/(2*(r*r+w*w))
    assert impulse(3,F(0),r,w)==(sharp,sharp)
    print('zero-wave-number auxiliary oscillator',sharp)
    for N in (6,8,10):
        ints=[impulse(N,F(m,1000),r,w) for m in (1,2,3)]
        avg=tuple(sum(x)/3 for x in zip(*ints))
        print('N',N,'m = 1, 2, 3',*(show(q) for q in ints))
        print('equal mixture',show(avg))
        if N>6:
            assert all(a<=c<=d<=b for (a,b),(c,d) in zip(old,ints))
        old=ints
    assert F(49,100)<avg[0]<=avg[1]<sharp

if __name__=='__main__':
    main()
