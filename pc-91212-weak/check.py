"""Deterministic diagnostics for the real and complex forms of the objective."""
import cmath
import math
import random
from fractions import Fraction as F

rng = random.Random(91212)
def dot(x, y):
    return sum(a*b for a,b in zip(x,y))
def tr(A):
    return list(zip(*A))
def mul(A,B):
    return [[dot(x,y) for y in tr(B)] for x in A]
def diag(v):
    return [[a if i == j else 0 for j in range(len(v))] for i,a in enumerate(v)]
def ud(U, x, star):
    return [[sum(u*a*(v.conjugate() if star else v) for u,a,v in zip(row,x,col))
             for col in U] for row in U]
def check(m, nu, h1, h2):
    U = diag([1.0]*m)
    for _ in range(m*4):
        i,j = rng.sample(range(m),2)
        ang = rng.uniform(-3,3)
        c,s = math.cos(ang),math.sin(ang)
        phase = cmath.exp(1j*rng.uniform(-3,3))
        U[i],U[j] = ([c*x+s*y for x,y in zip(U[i],U[j])],
                     [phase*(c*y-s*x) for x,y in zip(U[i],U[j])])
    z = [0,1]+[rng.random() for _ in range(m-2)]
    p = [nu/(nu+x) for x in z]
    q = [nu*x/(1+nu*x) for x in z]
    b = [(x-y)/2 for x,y in zip(p,q)]
    s = (nu*nu-1)/(2*nu)
    a = [(nu-math.sqrt(1+4*s*s*x*x))/(2*s) for x in b]
    assert max(abs(x+y-2*t) for x,y,t in zip(p,q,a)) < 1e-11
    A,B = ud(U,a,True),ud(U,b,False)
    O = []
    for row in U:
        O.extend([[t for z in row for t in (z.real,-z.imag)],
                  [t for z in row for t in (z.imag,z.real)]])
    K = mul(mul(O,diag([r for pair in zip(p,q) for r in pair])),tr(O))
    KH = mul(K,diag([h1,h2]*m))
    Q = sum(dot(x,y) for x,y in zip(KH,tr(KH)))/2
    t,tau = (h1+h2)/2,(h1-h2)/2
    aligned = sum((h1*h1*x*x+h2*h2*y*y)/2 for x,y in zip(p,q))
    phase = 8*t*tau*sum(x*y*sum(c.imag**2 for c in col)
                        for x,y,col in zip(a,b,tr(U)))
    loss = 2*tau*tau*sum(c.imag**2 for row in A+B for c in row)
    assert abs(aligned-phase-loss-Q)<1e-9
    phi = rng.uniform(-3,3)
    e = [rng.gauss(0,1) for _ in range(m)]
    e = [x/math.sqrt(dot(e,e)) for x in e]
    w = [x*y for x in e for y in (math.cos(phi),math.sin(phi))]
    mean = dot(w,[dot(row,w) for row in K])
    alt = sum(e[i]*e[j]*(A[i][j]+cmath.exp(-2j*phi)*B[i][j]).real
              for i in range(m) for j in range(m))
    assert abs(mean-alt)<1e-10 and -1e-12<=alt<=1+1e-12

cases = 0
for size in [2,3,4,7,12]:
    for noise in [1.01,2,1+math.sqrt(2),3.2,12]:
        for H in [(1,-1),(1,-0.97),(1,0),(1,.1),(1,1)]:
            check(size,noise,*H)
            cases += 1
print("Real precision vs exact loss and mean:",cases,"cases passed")

# Appendix B. In Q[sqrt(2)] verify the exact second-order coefficients.
def add(x,y):
    return (x[0]+y[0],x[1]+y[1])
def scale(a,x):
    return (a*x[0],a*x[1])
def prod(x,y):
    return (x[0]*y[0]+2*x[1]*y[1],x[1]*y[0]+x[0]*y[1])
one = (F(1),F(0))
alpha = (F(-1),F(1))
q = F(15,16)
b2 = scale(2,alpha)
assert add(prod(alpha,alpha),b2) == one
assert prod(alpha,add(scale(2,one),alpha)) == one
circle = scale(F(1,8),b2)
origin = add(scale(F(1,4),alpha),scale(F(1,4),prod(b2,alpha)))
assert add(origin,scale(-1,circle)) == scale(F(1,2),prod(alpha,alpha))
relaxed = add(scale(q*q/4,alpha),circle)
gap = add(relaxed,scale(-1,origin))
assert gap == scale(F(1,4),prod(alpha,add(scale(q*q,one),scale(-2,alpha))))
assert (1+q*q/2)**2 > 2
print("Exact relaxed excess coefficient:",gap[0],"+",gap[1],"* sqrt(2) > 0")

