"""Two-root test. All bounds use fractions. No external packages."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
def root(r):
    return Q(isqrt(r.numerator*10**12//r.denominator)+1,10**6)

@lru_cache(None)
def row(lo,hi,e,E):
    L=lambda y,t:t*(1+2*y)/(2+2*y)
    v=hi-max(L(hi,e),hi/(2+2*hi))
    g=max(0,1-(E*(1+2*lo)-lo)/L(lo,E))
    c=root(2*(1+hi)/((1-hi)*(1+2*hi)))
    return v,g,c

def bound(l,a,j,b,e,E):
    u,g,c=row(l,a,e,E)
    v=row(j,b,e,E)[0]
    h=max(0,2*j-E*(1+2*j))
    k=(1+b)/2
    m=k+(1+b)*u*v/(1-a*b)
    assert 0<=g<=1 and 0<k<=m<1
    T=1/(1-m)
    W=1/(1-k)
    n=(T-W)/2
    assert n<1
    N=n-(1/(1-m*g)-1/(1-k*g))/2
    w=1-n
    A=E*N+(E-h)*(W if E>=h else 2/(1-j))
    R=max(0,2-2*E-E/j) if j>0 else 0
    D=c*(a-j)/(1+j)
    def charge(r,penalty):
        Z=1/(1-m*max(g,r))
        return A+max(0,h-E)*(T-Z)+c*b*(W+T-Z-w*penalty)
    return max(charge(R,0),charge(R-D,1))

def excluded(l,a,e,E):
    low=(1+2*l)/(2+2*l)
    high=(1+2*a)/(2+2*a)
    r0=(1-E)*low
    r1=(1-e)*high
    L=e*low
    p=1/(2+2*a)
    B=r0*(p*p+p*L+L*L)
    D=1-r1
    tail=lambda i:D**i+(B*D**(i-2) if i>=2 else 0)
    cost=Q(1,2)+sum(tail(i)/(2*i*(i+1)) for i in range(1,11))
    cost+=(p+r0)*L*tail(1)/2+(p+r0)**2*L**2*tail(2)/2
    return 2+2*l-2*l*(1+l)/(E*(1+2*l))<cost

def certify_speed(e,E):
    top=E/(1-2*E)
    for i in range(500,0,-1):
        a=Q(i,1000)
        if a-Q(1,1000)>=top:continue
        if not excluded(a-Q(1,1000),a,e,E):return a
    raise AssertionError
def verify(e,E,fast=False):
    top=certify_speed(e,E) if fast else E/(1-2*E)
    stk=[(Q(0),top,Q(0),top,0)]
    best=0
    count=0
    depth=0
    while stk:
        l,a,j,b,i=stk.pop()
        if j>a or 2*b<e*(1+2*b):continue
        b=min(b,a)
        l=max(l,j)
        B=bound(l,a,j,b,e,E)
        if B<Q(19999,10000):
            count+=1
            depth=max(depth,i)
            best=max(best,B)
            continue
        if i>=32:
            raise ArithmeticError(tuple(float(x) for x in [l,a,j,b,B]))
        if b-j>=a-l:
            s=(b+j)/2
            stk.extend([(l,a,j,s,i+1),(l,a,s,b,i+1)])
        else:
            s=(l+a)/2
            stk.extend([(l,s,j,b,i+1),(s,a,j,b,i+1)])
    print(e,E,top,'boxes',count,'max depth',depth,'upper in millionths',-(-best*10**6//1))
if __name__=='__main__':
    verify(Q(0),Q(11,50))
    verify(Q(11,50),Q(2,9))

    verify(Q(2,9),Q(24,100),True)
    verify(Q(24,100),Q(245,1000),True)
    verify(Q(245,1000),Q(1,4),True)

# Check the velocity-only prefix assertions separately. The gaps are not randomized.
# Coordinates increase left to right. No ties involving an incoming pair.
from itertools import product
from itertools import accumulate

def survivors(word,gaps,left):
    pos=list(accumulate((0,)+gaps))
    if left:pos=[-x for x in pos]
    alive=set(range(len(word)))
    times=[]
    for j,w in enumerate(word):
        for i in range(j):
            if word[i]==w:continue
            t=Q(pos[j]-pos[i],word[i]-w)
            if t>0:times.append((t,i,j))
    for t,i,j in sorted(times):
        if i in alive and j in alive:
            alive.remove(i)
            alive.remove(j)
    return alive

def prefixes(R,L):
    # R,L are integer velocities, not probabilities, in this test.
    count=0
    for m in [1,3,5]:
        for word in product([L,0,R],repeat=m):
            possible=True
            if m==3 and word[0]>=word[1]:possible=False
            if m>1 and word[0]==R:possible=False
            sure=word[-1]==L and all(word[i]!=L and word[i+1]==L for i in range(0,m-1,2))
            for gaps in product([2,3],repeat=m-1):
                if word[-1]==R and survivors(word,gaps,True)=={m-1}:
                    assert possible
                if sure:assert survivors(word,gaps,False)=={m-1}
                count+=1
    print('velocity and internal-gap cases at',R,L,':',count)
if __name__=='__main__':
    prefixes(29,-31)
    prefixes(31,-29)
