"""Integer enclosure of the two-variable relaxation in proof.md. Python 3."""
from math import isqrt
from fractions import Fraction as F
from collections import Counter

# Every nonnegative bound in box() represents the integer divided by D.
D = 1 << 44
goal = (231*D)//2000
def up(p,q):
    assert p>=0 and q>0
    return (p+q-1)//q
def prod(x,y):
    return up(x*y,D)
def sq(x):
    return prod(x,x)
def pow6(x):
    return x**6//D**5

def box(a,A,z,Z):
    # a,A and z,Z are lower and upper endpoints for a and y^(1/6).
    y,Y = pow6(z),up(Z**6,D**5)
    if 27*a**3 > Y*D**2:
        return 'spectrum'
    # f = sqrt(3 a y)/4, k = 3/(2 sqrt(f)).
    f = up(isqrt(3*A*Y)+1,4)
    if 4*f < goal:
        return 'small determinant'
    L = D-a
    B = D-y
    T = max(sq(B),2*sq(D-z**3//D**2),3*sq(D-z*z//D))
    total = sq(L)+T
    if prod(f,total) < goal:
        return 'trace'
    if a==0 or y==0:
        return None
    k = (3*D*D)//(2*(isqrt(f*D)+1))
    W = up(L*L,a)+up(B*B,y)
    if f*W < goal*k:
        return 'inverse moment'
    # At P >= goal/D, R >= goal/f, and P tr(G^-1) + 9 R^2/(4 S) <= 3 total.
    S = L+3*(D-z*z//D)
    J = D*D//A + 3*D**3//(Z*Z)
    R = goal*D//f
    if S and goal*J//D + 9*R*R//(4*S) > 3*total:
        return 'self loss'
    if y>A and y*k>D*D and B:
        U = max(D,up(D**3,a*k))
        V = up(D**3,y*k)
        # Gain = (1-v)(y-a)^2/[B (L(u-1)+B(1-v))].
        # It increases with 1-v. Substitute V first in both places.
        den = B*(L*(U-D)+B*(D-V))
        if den:
            gain = (D-V)*(y-A)**2*D//den
            beta = max(sq(V),D-gain)
            if prod(f,sq(L)+prod(beta,T)) < goal:
                return 'two slopes'
            if V<D:
                # Add the gap at the switch to the first-mode price.
                Vlow=(2*isqrt((isqrt(3*a*y)//4)*D)*D)//(3*Y)
                gap=max(0,D-gain-Vlow*Vlow//D)
                charge=up(gap*B*L*(U-D),D*D*(D-V))
                if prod(f,sq(L)+charge+prod(sq(V),T))<goal:
                    return 'other slope'
    # Dominant radius. Try a dyadic m above one half.
    # If r>=m, the concave function phi(t) must reach 4*f_min*m^2/9.
    # Check monotonicity at L to bound phi over [m,L]. All variables are exact integers.
    # For speed, set m slightly above the zero of phi(L)-4*f_min*m^2/9.
    flow=isqrt(3*a*y)//4
    if L>D//2 and S<2*D and flow:
        lo,hi=D//2,L
        for it in range(18):
            M=(hi+lo)//2
            if 9*(D-L)*(L**3*D-M**4)<4*flow*M*M*L*D:
                hi=M
            else:lo=M
        M=hi
        # phi(s)=(1-s)(s*s-m^4/s). At L check that its derivative is nonnegative.
        if (2*L*D-3*L*L)*L*L+M**4>=0 and 9*(D-L)*(L**3*D-M**4)<4*flow*M*M*L*D:
            if prod(f,sq(M)+sq(max(0,S-M)))<goal:
                return 'radius'
    return None

def cover():
    count=Counter()
    stack=[(0,D,0,D,0)]
    area=0
    maximum=0
    while stack:
        a,A,z,Z,n=stack.pop()
        tag=box(a,A,z,Z)
        if tag is not None:
            count[tag]+=1
            maximum=max(maximum,n)
            area+=(A-a)*(Z-z)
            continue
        if n>=35:
            raise ArithmeticError((a/D,A/D,z/D,Z/D))
        h=(a+A)//2
        j=(z+Z)//2
        for l,r in [(a,h),(h,A)]:
            for i,k in [(z,j),(j,Z)]:
                stack.append((l,r,i,k,n+1))
    assert area==D*D
    print("General bound < 231/2000. Exact area 1. Depth",maximum)
    print("Leaf boxes",sum(count.values()),sorted(count.items()))

def uniform():
    # 3 <= k <= 11/2. Bound decreasing prefactor at left, increasing bracket at right.
    for i in range(300,550):
        a,b=F(i,100),F(i+1,100)
        factor=9*(a-1)**2/(4*a**4)
        bracket=1+F(4,27)*max(0,9*(b-1)/(9-b)-4)
        assert factor*bracket <= F(1,9)
        if i>300:
            assert factor*bracket < F(1,9)
    # k >= 11/2. Rational lower bounds on (27/k^4)^(1/n) at the endpoint.
    k=F(11,2)
    for n,p in enumerate([29,171,308,414],1):
        w=F(p,1000)
        assert w**n<=27/k**4
        assert 27/k**4<(F(n,n+4))**n
        assert F(9,4)*n*(1-w)**2/k**2 < F(1,9)
    print("Equal intensities <= 1/9. 250 intervals and 4 spectral tails.")
if __name__=='__main__':
    uniform()
    cover()
