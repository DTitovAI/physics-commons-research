"""PC-91722. Outward dyadic bounds for two three-variable inequalities.
Run with Python 3.10+ (ordinary mode, assertions enabled). Standard library only.
"""
from functools import lru_cache
from fractions import Fraction as F
from math import comb
from collections import Counter

assert __debug__
U = 1 << 56
def up(p, q):
    assert q > 0
    return -(-p // q)

@lru_cache(maxsize=120000)
def functions(x):
    # Input x/U in [0,16]. C=cosh, S=sinh, J=x int_0^1 t^2(1+cosh(xt))dt.
    # Store lower C and S, upper C, S and J.
    assert 0 <= x <= 16*U
    lo = hi = U
    cl = sl = ch = sh = 0
    jh = up(x, 3)
    for i in range(73):
        if i % 2:
            sl += lo
            sh += hi
        else:
            cl += lo
            ch += hi
            jh += up(x*hi, U*(i+3))
        lo = lo*x//(U*(i+1))
        hi = up(hi*x, U*(i+1))
    # Sum beyond index 72 bounded by 2 times the first omitted term.
    return cl, sl, ch+2*hi, sh+2*hi, jh+up(2*x*hi, U)

@lru_cache(maxsize=60000)
def tanlo(x):
    c,s,C,S,_ = functions(x)
    return (c+s-U)*U//(C+S+U)

@lru_cache(maxsize=60000)
def cothlo(x):
    if x == 0 or x > 8*U:
        return U
    c,s,C,S,_ = functions(x)
    return max(U,c*U//S)

def box(k,K,b,B,r,R):
    # Closed box with implicit denominator U. Upper-case endpoints are upper bounds.
    t = tanlo(k)
    if not tanlo(K):
        raise ArithmeticError('subdivision exhausted')
    q = up(K*U,tanlo(K))              # upper bound on k/tanh(k/2)
    a = U*U//B                        # lower bound on 1/b
    d = b*r//U
    if a*a+d*d > (q-b)**2:
        return 'perimeter'
    e = U-t*t//U
    if (b*d//U)**2*(U*U-e*e) > e*e*U*U:
        return 'angle'
    mid0, mid1 = k*b//U, up(K*B,U)
    low0 = mid0*(U-R)//U
    low1 = up(mid1*(U-r),U)
    high0 = mid0*(U+r)//U
    high1 = up(mid1*(U+R),U)
    delta = up(B*R,U)
    D = up(K*delta,U)
    ct = cothlo(up(K*U,b))
    h = 2*U-t*ct//U
    def H(x,y):
        return U+2*functions(y)[2]-t*functions(x)[1]//U
    v = H(mid0,mid1)
    w = H(low0,low1)
    def enough(l,L,z,cost):
        # G_2 + arclength credit - integral charge, all bounds taken outward.
        if z <= 0:
            return True
        bonus = ct*(2*U*U+l*l//6)//(q*z)
        G = t*(U+functions(l)[0])//U + l//3 - up(h*functions(L)[4],U)
        return G + bonus > up(D*cost,24*U)
    if not enough(low0,low1,q-a-d,3*v+7*w):
        return None
    if not enough(high0,high1,q-a+delta,v+w):
        return None
    return 'residual'

def certify():
    stats = Counter()
    stack = [(0,8*U,U//9,U,0,U,0)]
    while stack:
        *p,depth = stack.pop()
        label = box(*p)
        if label is not None:
            stats[label] += 1
            continue
        if depth > 60:
            raise ArithmeticError((depth,p))
        # Split the widest coordinate after rescaling.
        i = max((0,2,4),key=lambda j:(p[j+1]-p[j])*(1,0,3,0,2)[j])
        m = (p[i]+p[i+1])//2
        assert p[i] < m < p[i+1]
        left, right = p[:],p[:]
        left[i+1] = right[i] = m
        stack.append((*left,depth+1))
        stack.append((*right,depth+1))
    print("Dyadic leaves",dict(sorted(stats.items())),sum(stats.values()))

# Additional checks. These are not used in the interval proof.
def algebra():
    p=[F(2),-F(1,6),-F(1,72),F(1,1008),F(362,3628800)]
    for j in range(5):
        assert sum(p[i]*8**i*F(comb(j,i),comb(4,i)) for i in range(j+1))>0
        assert sum(p[i]*comb(i,j)*8**(i-j) for i in range(j,5))>0
    print("Rectangle polynomial: Bernstein and translated coefficients positive")

def consistency():
    from math import cosh, sinh, tanh, hypot, cos, pi
    from random import Random
    rng=Random(91722)
    # Normalized Gauss-Legendre on [-1,1].
    nodes=[]
    N=36
    for i in range(N):
        z=cos(pi*(i+.75)/(N+.5))
        for _ in range(8):
            p,q=1.,z
            for j in range(2,N+1):
                p,q=q,((2*j-1)*z*q-(j-1)*p)/j
            deriv=N*(z*q-p)/(z*z-1)
            z-=q/deriv
        nodes.append((z,1/((1-z*z)*deriv**2)))
    def mean(f):
        return sum(w*f(z) for z,w in nodes)
    def f(y):
        return 1+cosh(y)
    signs=(-1,1)
    for _ in range(128):
        k=rng.uniform(.2,5)
        T=tanh(k/2)
        A=k*rng.uniform(1,1.85)
        B=k*k/A
        D=B*rng.uniform(0,.85)
        p=B*rng.uniform(-.75,.75)
        c=p*D/B+(1-D/B)*A*rng.uniform(-.95,.95)
        def L(x):return B+D*x
        def W(x):return p+c*x
        def F(y):return T*f(y)-sinh(y)
        def H(y):return 1+2*cosh(y)-T*sinh(y)
        def point(u,v):return (A*u+v*W(u),v*L(u))
        pts=[point(s,t) for s,t in [(1,1),(-1,1),(-1,-1),(1,-1)]]
        # Independent direct boundary quadrature, with actual lengths.
        direct=0
        for (x,y),(X,Y) in zip(pts,pts[1:]+pts[:1]):
            nx,ny=(Y-y)/2,(x-X)/2
            def edge(t):
                h=x-ny*(1+t)
                g=y+nx*(1+t)
                return (T*hypot(nx,ny)*f(h)*f(g)
                        -nx*sinh(h)*f(g)-ny*sinh(g)*f(h))
            direct+=mean(edge)
        def block(a,l,w):
            h=2-T/tanh(a)
            # Integrate the generating function for sum G_m w^m/m!.
            return sinh(a)*(T*f(l)*(cosh(w)-1)+
                l*mean(lambda t:(cosh(t*w)-1)*(1-h*f(l*t))))
        split=2*(F(A)*(B+sinh(B))+F(B)*(A+sinh(A)))+2*block(B,A,D)
        split+=2*D*mean(lambda u:sinh(A*u)*(cosh(W(u))-1)*H(L(u)))
        for s in signs:
            v,h=L(s),W(s)
            split+=block(A,v,h)
            split+=T*(hypot(v,h)-v)*mean(lambda t:f(s*A+h*t)*f(v*t))
            split+=T*(hypot(A+s*c,D)-A-s*c)*mean(
                lambda t:f(A*t+s*W(t))*f(L(t)))
        scale=f(A+abs(c)+abs(p))*f(B+D)
        assert abs(direct-split) < 1e-10*scale
    print("Whole boundary vs integrated decomposition: 128 deterministic diagnostics passed")

if __name__ == '__main__':
    algebra()
    consistency()
    certify()
