"""Second enclosure in different rational coordinates, no external dependencies."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from math import comb, sqrt
g=Q(231,2000)
def test(b,c,w,h):
    # a=b^4/3, y=w^12, k=3/(b*w^3), f=b^2*w^6/4.
    if b>h:
        return 'outside'
    f=c*c*h**6/4
    if 4*f<g:
        return 'tiny'
    A=1-b**4/3
    B=1-w**12
    C=max(n*(1-w**(12//n))**2 for n in (1,2,3))
    T=A*A+C
    if f*T<g:
        return 'T'
    if b and w:
        if f*c*h**3*(3*A*A/b**4+B*B/w**12)<3*g:
            return 'W'
        if g*(3/c**4+3/h**4)+9*g*g/(4*f*f*(A+3*(1-w**4)))>3*T:
            return 'R'
        if B and w**12>c**4/3:
            # Use k in the two reciprocal factors directly.
            v=c/(3*w**9)
            if v<1:
                excess=max(Q(0),h**3/b**3-1)
                loss=(w**12-c**4/3)**2/(B*B+B*A*excess/(1-v))
                if f*(A*A+C*max(v*v,1-loss))<g:
                    return 'cap'
                if f*(A*A+max(0,1-loss-(b/(3*h**9))**2)*A*B*excess/(1-v)+C*v*v)<g:
                    return 'cap2'
    if b and w and A>Q(1,2) and f*T>=g:
        s=A+3*(1-w**4)
        p=b*b*w**6/4
        # Floats only propose a rational test point. All inequalities use exact fractions.
        if s<2 and A<1:
            u=float(4*p/(9*(1-A)))
            t=float(A)
            candidate=t*sqrt(2/(u+sqrt(u*u+4*t)))
            m=Q(int(candidate*10**6)+1,10**6)
            if Q(1,2)<m<=A and f*(m*m+max(0,s-m)**2)<g:
                if 2*A-3*A*A+m**4/A**2>=0 and (1-A)*(A*A-m**4/A)<4*p*m*m/9:
                    return 'single'
    return None

def general():
    queue=[(Q(0),Q(1),Q(0),Q(1),0)]
    result=Counter()
    area=0
    while queue:
        x,y,w,h,d=queue.pop()
        status=test(x,y,w,h)
        if status:
            area+=(y-x)*(h-w)
            result[status]+=1
        else:
            assert d<60,(float(x**4/3),float(w**12))
            if d%2==0:
                m=(x+y)/2
                queue.extend([(x,m,w,h,d+1),(m,y,w,h,d+1)])
            else:
                m=(w+h)/2
                queue.extend([(x,y,w,m,d+1),(x,y,m,h,d+1)])
    assert area==1
    print('Rational cover verified',sum(result.values()),sorted(result.items()))

def polynomial():
    # For 3<=k<=11/2 and v in [0,1], multiply by 36 k^4(9-k).
    # 4 k^4(9-k)-81 (k-1)^2 ((9-k)v+9(k-1)v(1-v)^2).
    # Check its degree (5,3) Bernstein coefficients on subrectangles.
    C={}
    for i,x in [(4,36),(5,-4)]:
        C[i,0]=x
    for i,x in enumerate([1,-2,1]):
        for l,z in enumerate([9,-1]):
            C[i+l,1]=C.get((i+l,1),0)-81*x*z
        for l,z in enumerate([-9,9]):
            for j,p in enumerate([1,-2,1],1):
                C[i+l,j]=C.get((i+l,j),0)-81*x*z*p
    corners=0
    for s,t in product(range(10),range(8)):
        u,v=Q(12+s,4),Q(t,8)
        def factor(i,j,p,r,n):
            return sum(comb(i,a)*p**(i-a)*r**a*Q(comb(j,a),comb(n,a))
                       for a in range(min(i,j)+1))
        K=[[factor(i,j,u,Q(1,4),5) for j in range(6)] for i in range(6)]
        V=[[factor(i,j,v,Q(1,8),3) for j in range(4)] for i in range(4)]
        for j,m in product(range(6),range(4)):
            f=sum(val*K[i][j]*V[l][m] for (i,l),val in C.items())
            assert f>=0
            if f==0:
                assert (s,t,j,m)==(0,7,0,3)
                corners+=1
    assert corners==1
    for n in (1,2,3,4):
        y=Q(27*16,11**4)
        lo=max(i for i in range(10001) if Q(i,10000)**n<=y)
        assert y<Q(n,n+4)**n
        assert Q(9,121)*n*(1-Q(lo,10000))**2<Q(1,9)
    print('Bernstein coefficients and tails verified. Only contact at k=3, v=1.')
if __name__=='__main__':
    polynomial()
    general()
