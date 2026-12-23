"""Rigorous enclosures for the infinite cube example. Python 3.9+, no packages."""
from math import isqrt
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict

def check(cond):
    if not cond:
        raise ArithmeticError("certificate failed")

def atan_inv(n):
    s = sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(36))
    return s,s+Q(1,73*n**73)

a,b = atan_inv(5)
c,d = atan_inv(239)
pi0,pi1 = 16*a-4*d,16*b-4*c
# Machin identity, and integer square root.
Z = 10**22
u = isqrt(2*Z**2)
r0,r1 = Q(u,Z),Q(u+1,Z)
def down(x):
    return x.numerator*Z//x.denominator
def up(x):
    return -down(-x)
# Fourier mass in units of 1/Z. lane 0,1 are sin sums/differences.
# lane 2,3 are cos sums/differences.
def axis(j,lane):
    if j==0:
        return (3*Z//4,)*2 if lane==2 else (0,0)
    z = j%8
    mult = (2 if j%2 else 0,4 if j%4==2 else 0,
            4 if j%4==0 else 0,2 if j%2 else 0)[lane]
    if not mult or z==0:
        return 0,0
    if z in (1,7):
        lo,hi=(2-r1)/4,(2-r0)/4
    elif z in (3,5):
        lo,hi=(2+r0)/4,(2+r1)/4
    elif z==4:
        lo=hi=Q(1)
    else:
        lo=hi=Q(1,2)
    return down(Q(3*mult,8)*lo**2*(8/(j*pi1))**4),up(Q(3*mult,8)*hi**2*(8/(j*pi0))**4)

N = 39
def spectrum(bits):
    axes=[]
    for h in [bits[0],bits[1],bits[2]+2]:
        row=[(j,*axis(j,h)) for j in range(N+1) if axis(j,h)[1]]
        check(sum(a for j,a,b in row)<=Z)
        axes.append(row)
    W=defaultdict(lambda:[0,0])
    mass=0
    for (m,a,b),(n,c,d),(p,e,f) in product(*axes):
        l=m*m+n*n+p*p
        mass+=a*c*e
        # W is an interval for lambda times transverse weight.
        W[l][0]+=(m*m+n*n)*a*c*e
        W[l][1]+=(m*m+n*n)*b*d*f
    check(0<mass<=Z**3)
    return [(l,x//Z**2,-(-y//Z**2)) for l,(x,y) in sorted(W.items())],-((mass-Z**3)//Z**2)

def g(W,R,s):
    # g = 1 - sum W/(lambda-s). Tail at most R * L/(L-s).
    L=(N+1)**2
    check(0<=s<=4)
    lo=Z-up(Q(R,Z)*L/(L-s))
    hi=Z
    for l,a,b in W:
        v=l*s.denominator-s.numerator
        check(v!=0)
        x,y=(a,b) if v>0 else (b,a)
        lo+=(-y*s.denominator)//v
        hi-=x*s.denominator//v
    return Q(lo,Z),Q(hi,Z)

def roots(bits):
    W,R=spectrum(bits)
    B=Q(3+sum(bits),4)
    C=Q(15+sum(bits))
    def sign(s):
        h=C-s+4*(B-s)
        k=(C-s)*(B-s)
        lo,hi=g(W,R,s)
        mn=k+min(h*lo,h*hi)
        mx=k+max(h*lo,h*hi)
        return 1 if mn>0 else -1 if mx<0 else 0
    def enclose(a,b):
        a,b=Q(a),Q(b)
        t=sign(a)
        check(t and t==-sign(b))
        for _ in range(30):
            d=(b-a)/4
            for m in ((a+b)/2,a+d,b-d):
                v=sign(m)
                if v:
                    if v==t:
                        a=m
                    else:
                        b=m
                    break
            else:
                break
        check(sign(a)==t and sign(b)==-t and b-a<Q(1,1000))
        return a,b
    first=W[0][0]
    check(sign(0)==1 and sign(Q(4))==-1)
    if first<4:
        check(first in (2,3) and W[1][0]>4)
        span=[enclose(0,first-Q(1,1000)),enclose(first+Q(1,1000),4)]
    else:
        span=[enclose(0,4)]
    return W,R,span

def bracket(a,b):
    # Decimal output rounded outwards without binary floating point.
    def fmt(t):
        return str(t//10**6)+'.'+str(t%10**6).zfill(6)
    return '['+fmt(int(a*10**6))+','+fmt(-((-b*10**6)//1))+']'

def normterm(W,R,a,b):
    # -g'(s) by direct interval enclosure on a single gap.
    L=(N+1)**2
    lo=0
    hi=up(Q(R,Z)*L/(L-b)**2)
    for l,x,y in W:
        check(l<a or l>b)
        lo+=down(Q(x,Z)/max((l-a)**2,(l-b)**2))
        hi+=up(Q(y,Z)/min((l-a)**2,(l-b)**2))
    return Q(lo,Z),Q(hi,Z)

def weight(W,R,a,b):
    # In sector 001, x=(16-s)/(20-5s), y=(1-x)/2.
    check(b<4)
    x=(16-a)/(20-5*a)
    z=(16-b)/(20-5*b)
    check(0<x<=z and (1-x)*(1-z)>0)
    u,v=sorted([((1-x)/2)**2,((1-z)/2)**2])
    m,M=normterm(W,R,a,b)
    return x*x/(z*z+v+M),z*z/(x*x+u+m)

def main():
    count=0
    for bits in product(range(2),repeat=3):
        W,R,sp=roots(bits)
        count+=len(sp)
        print(''.join(map(str,bits)),*(bracket(a,b) for a,b in sp))
        if bits!=(0,0,1):
            continue
        l,h=g(W,R,Q(0))
        check(l<=Q(1,3)<=h)
        check(W[0][0]==3 and W[1][0]==11 and W[1][1]>0)
        # x susceptibility from explicit inversion, then from eliminating y.
        chi=Q(52,3)/(Q(4,3)*Q(52,3)-Q(4,9))
        check(chi==Q(13,17)==1/(1+Q(1,3)/(1+Q(4,48))))
        print('static x response',chi)
        # Two incorrect variants: missing the transverse square, or screening L twice.
        def solve(t):
            return (16+4*t)/(16+20*t)
        check(solve(-Q(1,3))!=chi and solve(Q(4,13))!=chi)
        c0=c1=chi
        for a,b in sp:
            w,q=weight(W,R,a,b)
            check(0<w<=q<1)
            print('x spectral weight',bracket(w,q))
            c0-=q/a
            c1-=w/b
        check(c0>0 and c1<Q(1,4))
        print('omitted static x response',bracket(c0,c1))
    check(count==10)
    print('bright',count,'dark',3,'finite checks passed')
if __name__=="__main__":
    main()
