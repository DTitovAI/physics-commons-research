"""Finite checks for the two-qubit theorem. Python 3, standard library."""
from fractions import Fraction as Q
from math import factorial, sqrt, cos, sin, cosh, sinh, atan2, exp, inf
assert __debug__
g, gamma, p, k = Q(1), Q(1,10), Q(1,3), Q(1,100)
m, h = (gamma+k)/2, (k-gamma)/2
a, b = m-gamma*p, -h-gamma*p

def dot(x,y):
    return sum(r*s for r,s in zip(x,y))

def matrix(w):
    # Backward time, v=2. Axial even, axial odd, transverse even,
    # transverse odd and accumulated scalar.
    return [(-m,h,-w,0,0),(h,-m,0,-2,0),(w,0,-m,0,0),
            (0,2,0,-m,0),(a,b,0,0,0)]

def step(M,t,Y):
    assert max(sum(map(abs,row)) for row in M) <= 3 and 0 < t <= 1
    z = list(Y)
    for n in range(1,41):
        Y = [dot(row,Y)*t/n for row in M]
        z = [x+y for x,y in zip(z,Y)]
    return z

def probability(seq):
    # All Taylor polynomials and exact exponentials have norm <= exp(3t).
    # Step error <= exp(3t)*(3t)^41/41!, telescope through the product.
    assert sum(t for w,t in seq)==1
    y = [1,1,0,0,0]
    for w,t in seq:
        y = step(matrix(w),t,y)
    z = (1+dot((1-p,-p,0,0,1),y))/2
    error = len(seq)*21*Q(3**41,factorial(41))  # exp(3)<21
    return z,error

def value(T,G,P,K):
    # g=1. Simpson integration purely as a floating point diagnostic.
    d = (K-G)/4
    ell=(K+G)/4
    u = min(T,atan2(sqrt(1-d*d),-d)/sqrt(1-d*d) if d<1 else inf)
    def square(t):
        v=sqrt(abs(1-d*d))
        C,S= ((1,t) if not v else (cos(v*t),sin(v*t)/v)
              if d<1 else (cosh(v*t),sinh(v*t)/v))
        return (exp(-ell*t)*(C+d*S))**2
    n=2048
    J=square(u)+G*u/(3*n)*sum((1 if i in (0,n) else 2 if i%2==0 else 4)*square(i*u/n)
                              for i in range(n+1))
    return 1-P*J,K-G*P+(G-K)*P*J

# tau>1: |delta|<1/40 and cos(omega r)>=1/2 on [0,1].
ref,er=probability([(0,Q(1))])
echo,ee=probability([(2,Q(1,10)),(-2,Q(1,10)),(0,Q(4,5))])
print('T=1, g=1, gamma=1/10, p=1/3, kappa=1/100')
print('exchange and echo midpoints (rounded)',float(ref),float(echo))
print('advantage minus error (rounded)',float(echo-ref-er-ee))
assert echo-ref-er-ee>Q(1,10**6)
print('certified strict improvement > 1/1000000')
Jhi=(1-ref+er)/p
assert k-gamma*p+(gamma-k)*p*Jhi<0
prob,D=value(1,float(gamma),float(p),float(k))
assert abs(prob-float(ref)) < 1e-12 and D<0
for T in (0.5,1,2,6):
    prev=1
    for K in (0,0.01,0.1,1,3,4.1,5,16):
        v,D=value(T,0.1,1/3,K)
        assert 2/3<v<prev and (D>0 or K<1/30)
        prev=v
    lo,hi=0,1/30
    for _ in range(42):
        mid=(lo+hi)/2
        if value(T,0.1,1/3,mid)[1]<0:lo=mid
        else:hi=mid
    print('diagnostic T, threshold, value at kappa=g',T,round(mid,9),round(value(T,.1,1/3,1)[0],9))

# Independent forward construction: build a real 4x4 density generator
# from the commutator and the three jump maps, without Bloch variables.
def forward(w,Y):
    Z=[Q(0)]*16
    # Forward K = -i H, the negative of the backward rotation.
    for i,j,u in [(0,3,Q(w,2)),(1,2,Q(1))]:
        for l in range(4):
            Z[4*i+l]+=u*Y[4*j+l]
            Z[4*j+l]-=u*Y[4*i+l]
            Z[4*l+i]+=u*Y[4*l+j]
            Z[4*l+j]-=u*Y[4*l+i]
    for mask,src,rate in [(2,2,gamma*(1-p)),(2,0,gamma*p),(1,1,k)]:
        for i in range(4):
            for j in range(4):
                x,y=(i&mask)==src,(j&mask)==src
                if x and y: Z[4*(i^mask)+(j^mask)]+=rate*Y[4*i+j]
                Z[4*i+j]-=rate*(x+y)*Y[4*i+j]/2
    assert sum(Z[::5])==0
    return Z

def replay(seq):
    Y=[Q(0)]*16
    Y[0],Y[10]=1-p,p
    for w,t in reversed(seq):
        X=Y[:]
        for n in range(1,41):
            X=[u*t/n for u in forward(w,X)]
            Y=[x+y for x,y in zip(X,Y)]
        assert sum(Y[::5])==1
    return Y[0]+Y[5]
assert replay([(0,Q(1))])==ref
assert replay([(2,Q(1,10)),(-2,Q(1,10)),(0,Q(4,5))])==echo
print('rational degree-40 products match the forward 4 by 4 master equation exactly')
