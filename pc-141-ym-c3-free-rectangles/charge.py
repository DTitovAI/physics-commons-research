"""Noncommuting color derivative and spectral truncation diagnostics."""
from math import sqrt,cos,sin,pi,exp,log1p
import random,json
rng=random.Random(103)
def mat(f):return [[f(i,j) for j in range(3)] for i in range(3)]
def mul(a,b):return mat(lambda i,j:sum(a[i][k]*b[k][j] for k in range(3)))
def adj(a):return mat(lambda i,j:a[j][i].conjugate())
def prod(*args):
    v=I
    for a in args:v=mul(v,a)
    return v
def comb(*terms):return mat(lambda i,j:sum(c*a[i][j] for c,a in terms))
def tr(a):return sum(a[i][i] for i in range(3)).real
def norm(a):return sqrt(max(0.,tr(mul(a,adj(a)))))
I=mat(lambda i,j:1. if i==j else 0.)
T=[]
for p,q in [(0,1),(0,2),(1,2)]:
    for z in [1,1j]:
        T.append(mat(lambda i,j:((i,j)==(p,q) and z/sqrt(2)) or
                    ((i,j)==(q,p) and z.conjugate()/sqrt(2)) or 0.))
for v,c in [([1,-1,0],2),([1,1,-2],6)]:
    T.append(mat(lambda i,j:(i==j)*v[i]/sqrt(c)))
cas=comb(*[(1,mul(t,t)) for t in T])
assert norm(comb((1,cas),(-8/3,I)))<1.e-13
def gen():return comb(*[(rng.uniform(-1,1),t) for t in T])
def expm(a,t):
    s=I
    for j in range(32,0,-1):
        s=comb((1,I),(1j*t/j,mul(a,s)))
    return s
def unit():return expm(gen(),.5)
for _ in range(40):
    X,Y=gen(),gen()
    A,B,U,V=[unit() for i in range(4)]
    Q=prod(U,B,adj(V),adj(A))
    H=prod(A,Y,adj(A))
    def f(t):
        return tr(prod(expm(X,t),U,B,adj(V),expm(Y,-t),adj(A)))
    t=2.e-4
    second=(2*f(0)-f(t)-f(-t))/(t*t)
    exact=tr(mul(comb((1,mul(X,X)),(1,mul(H,H)),(-2,mul(H,X))),Q))
    assert abs(second-exact)<2.e-6
    assert exact<=norm(comb((1,X),(-1,H)))**2+norm(comb((1,Q),(-1,I)))*(norm(X)**2+norm(H)**2)+1.e-10
# Verify the cyclic shift factor and bound in finite spectral examples.
omega=complex(cos(2*pi/3),sin(2*pi/3))
for _ in range(100):
    z=.6*rng.random()
    w=[1-z,z/2,z/2]
    assert abs(sum(a*omega**j for j,a in enumerate(w))-(1-1.5*z))<1.e-12
    for R in range(1,17):
        f=R/32
        assert sum(a**f*w[(i+1)%3]**(1-f) for i,a in enumerate(w))<=3*z**f+1.e-13
# Trial with small norm error, high energy contamination on the exact line.
for k in [4,8,16,32]:
    b=k**32
    u=1/k**2
    ps=[.5*(1-u*u),.5*(1-u*u),u*u]
    levels=[.1,.7,b]
    m=sum(ps[:2])
    mean=sum(a*x for a,x in zip(ps[:2],levels[:2]))/m
    assert abs(mean-.4)<1.e-12 and sum(a*x for a,x in zip(ps,levels))>k
    for t in [1,b,3*b,20*b]:
        assert sum(a*exp(t*log1p(-x/b)) for a,x in zip(ps,levels) if x<b)+1.e-12>=m*exp(t*log1p(-mean/b))
print(json.dumps(dict(casimir=round(tr(cas)/3,8),noncommuting=40,center_checks=1600,cutoff_examples=4)))
