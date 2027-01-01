"""Local illustrations for the analytic bounds. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, sqrt, cos, sin, log, expm1, log1p, fsum

# Exact determinant at the first step for a nonlinear asymmetric map,
# plus rational discretization of a total-positive integration kernel.
def vand(a, b, c):
    return (b-a)*(c-b)*(c-a)

def det(rows):
    (a,b,c),(d,e,f),(g,h,i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def F(x):
    return Q(3,4)*x+Q(1,8)*x*x/(1+x*x)

pts = list(range(-6,7))
trips = list(combinations(range(len(pts)),3))
for T in trips:
    xyz = [pts[i] for i in T]
    u = list(map(F,xyz))
    assert det([(1,v,v*v+Q(1,3)) for v in u])==vand(*u)
    assert vand(*u)>=Q(5,8)**3*vand(*xyz)
print("Scalar first step, exact triples:",len(trips))
grid = list(range(-3,4))
K = [[Q(1,2**((x-y)**2)) for y in grid] for x in grid]
K = [[a/sum(row) for a in row] for row in K]
indices = list(combinations(range(7),3))
B = [(Q(1),Q(x),F(x)**2+Q(x*x)) for x in grid]
P = [[sum(K[i][j]*B[j][k] for j in range(7))
      for k in range(3)] for i in range(7)]
for I in indices:
    terms = []
    for J in indices:
        w = det([[K[i][j] for j in J] for i in I])
        assert w>0
        terms.append(w*det([B[j] for j in J]))
    assert sum(terms)==det([P[i] for i in I])
print("Positive Gaussian minors and composition identity (exact):",
      len(indices)**2,len(indices))

# Squared radial recursion for the extremal linear contraction.
cases=0
for theta in [0.5,0.31,0.01,1e-5,1e-10,1e-13]:
    q=1-theta
    for m in (1,2,17,100000):
        k=3.5
        h=theta/k
        l=sqrt(2*h*m/(theta*(2-theta)))
        def g(x):
            return sqrt(x*x+2*h*m)
        def s(j):
            return sqrt(-expm1(2*j*log1p(-theta)))
        prod=1.
        for j in range(50):
            u,v=q*l*s(j),q*l
            base=(u+v)/(g(u)+g(v))
            assert abs(base-q*(1+s(j))/(1+s(j+1)))<3e-15
            prod*=base*q
            assert abs(prod-(q**(2*(j+1)))/(1+s(j+1)))<3e-14
            for du,dv in [(0.,0.),(.01,.5),(1.,0.),(50.,20.)]:
                assert (u+v+du+dv)/(g(u+du)+g(v+dv))>=base-1e-14
                cases+=1
print("Radial secant tests including tiny steps:",cases)

# Numerical radial quadrature for the sign change in section 5.
# Integrate U analytically using Gaussian characteristic functions.
def tangent(D):
    c,e = .75,1/32
    mid=sqrt(D-1)
    rows=[]
    # Relative chi density, dr = 0.005, omitted tails not certified.
    for j in range(-2000,2001):
        w=j/200
        r=mid+w
        if r<=0:continue
        wt=exp((D-1)*log1p(w/mid)-w*(2*mid+w)/2)
        a=sqrt(1+r*r)
        b=a-sqrt(D)
        v=2*c*c-2*c*e*exp(-.5)*(sin(b)+cos(b)*r*r/a)
        v+=2*e**2*exp(-2)*(sin(b)**2-cos(b)**2*r*r/a**2)
        rows.append((wt,wt*v))
    return fsum(b for a,b in rows)/fsum(a for a,b in rows)
for D in (100,10000,1000000):
    val=tangent(D)
    print("Illustrative normalized curvature factor D =",D,format(val/sqrt(D),".7f"))
    assert (val<0)==(D>100)
print("Analytic limit:",format(-2*.75/32*exp(-.75),".7f"))
# Tangent at a double point and comparison against #18612.
def derivative(x):
    return Q(3,4)+Q(1,4)*Q(x,(1+x*x)**2)
count=0
for x,z in product(pts,repeat=2):
    if x==z:continue
    lhs=derivative(x)*(F(z)**2-F(x)**2)-2*F(x)*derivative(x)*(F(z)-F(x))
    assert lhs>=Q(5,8)**3*(z-x)**2
    count+=1
print("Unnormalized scalar tangent checks:",count)
assert 12*log(2)<9
for k in (1,2,4,20):
    q=Q(1,2)
    b=1-Q(1,2*k)
    n=20
    our=784*k*k*b**(2*n)/q**(6*n)
    earlier=16*(12*(1+(b/q)**n)*k*k+4*k)*b**(2*n)/q**(6*n)
    assert (our<earlier)==(k>1)
    print("TV bound ratio at n=20, h beta=1/2, k =",k,format(float(our/earlier),".6g"))
