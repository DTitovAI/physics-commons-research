"""Finite checks for the paired spectral test. Standard library only."""
import math
from fractions import Fraction as F
def mean(i):return F(math.comb(2*i,i),4**i)
def add(p,q):return [(p[k] if k<len(p) else F(0))+(q[k] if k<len(q) else F(0)) for k in range(max(len(p),len(q)))]
def scale(a,p):return [a*x for x in p]
def prod(p,q):
 r=[F(0)]*(len(p)+len(q)-1)
 for j,x in enumerate(p):
  for k,y in enumerate(q):r[k+j]+=x*y
 return r
def dot(p,q):
 return sum(c*mean(k) for k,c in enumerate(prod(p,q)))
def mode(j):
 a,b=[F(1)],[F(-1),F(2)]
 for _ in range(j):a,b=b,add(prod([F(-2),F(4)],b),scale(-1,a))
 return a
def omitted(l):
 a=F(1,4*(l+1)**2)
 g=scale(1/(1+a),add([F(0),F(1)],scale(a*(-1)**(l+1),mode(l+1))))
 p=scale(1/(1+a),[F(0),F(1)])
 assert all(dot(add(g,scale(-1,p)),mode(k))==0 for k in range(l+1))
 B=dot(g,g)-dot(p,p)
 assert g[0]==a/(1+a) and p[0]==0 and B==g[0]**2/2
 print("order",l,"signed",p[0],"selected",g[0],"squared residual",B)
def stress():
    log,exp,sqrt=math.log, math.exp, math.sqrt
    D=7/16
    def logsinh(x):
        return x-log(2)+math.log1p(-exp(-2*x))
    def logcosh(x):
        return x-log(2)+math.log1p(exp(-2*x))
    def y(s,E):
        return s*s*2*math.asinh(sqrt(math.expm1((1-E)/(s*s))))
    def diff(s,E):
        return 2*(logsinh(y(s,E))-logcosh(y(s,0)))
    def w(j):return -(j+3)*log(2)
    def A(j):return D/(j+1)
    s=1
    print('stage log2(s) contact exponent bump squared-norm exponent')
    for j in range(1,11):
        last=s
        while True:
            s*=2
            base=diff(s,A(j))
            ratio=sum(exp(w(i)+diff(s,A(i))-base) for i in range(1,j))
            cap=-j*log(2)-5*last
            t=diff(s,D)-log(4)
            if ratio<=exp(w(j))/2 and t-base<cap-log(2) and all(w(i)+diff(s,A(i))-base<cap-log(2*j) for i in range(1,j)):break
        width=t-base-w(j)+log(2)
        assert width<0
        cost=-(2*t+width/2+log(8/15))/s
        print(j,s.bit_length()-1,round(-width/s,6),round(cost,6))
    assert 2.4<cost<2.5

def signed():
    # Work in the variable y=z^2, arcsine moments in z.
    v=[F(0),F(1)]
    other=[F(0),F(0),F(1)]
    f=[F(1,9), F(0), F(8,9)]
    assert dot(f,[F(3),F(-4)])==0 and f[0]==F(1,9)
    def resid(g):
        return dot(g,g)-dot(g,v)**2/dot(v,v)
    assert resid(f)>0 and resid(other)>0
    for c in (F(1),F(1,13),F(1,700)):
        for t in (F(0),F(1,9),F(2)):
            assert resid([c,t])==c*c/3
    # Dropping the paired moment can give a negative squared residual.
    assert dot(v,[1])**2-dot(v,v)<0
    # A second zero level orthogonal to the vacuum has normalized
    # response 1 at every order. A time difference erases it.
    assert resid([F(1)])==F(1,3) and resid([F(1-1)])==0
    print("paired controls: exact projection 1/3, missed low mass 1/9, extra zero level detected")

def kernel():
    # Independent Chebyshev recurrence versus the two exponential terms.
    from math import exp,cosh,asinh,sqrt,expm1
    for n in [1,2,3,5,9,16,25]:
        for u in [0.,0.125,1.,2.,3.5,4.]:
            N=n*n
            y=2*exp((u/(4*n))**2)-1
            a,b=1.,y
            for j in range(N):a,b=b,2*y*b-a
            x=4*N*asinh(sqrt(expm1((u/(4*n))**2)))
            assert math.isclose(4*a*a,2+exp(x)+exp(-x),rel_tol=2e-9)
    # A signed measure with two different energies can give a zero
    # at one order, while growth on later orders detects the lower level.
    K=lambda n,u:cosh(2*n*n*asinh(sqrt(expm1((u/(4*n))**2))))**2
    c=K(1,3)/K(1,2)
    assert abs(K(1,3)-c*K(1,2))<1e-12
    rates=[math.log(1+abs(K(n,3)-c*K(n,2)))/n for n in (4,8,16,32,64,128)]
    assert max(rates)<3 and rates[-1]>2.98
    print('signed rates after one cancellation',*(round(q,5) for q in rates))

def transform():
    # A'(w)=( (1-exp(-w^2))/w^2 )^(-1/2). Recover series by exact
    # polynomial multiplication, then form H by exponentiating.
    def inverse_root(m):
        q=[F((-1)**i,math.factorial(i+1)) for i in range(m+1)]
        g=[F(1)]
        for i in range(1,m+1):
            g.append(-prod(q,prod(g,g))[i]/2)
        assert prod(q,prod(g,g))[:m+1]==[1]+[0]*m
        return g
    g=inverse_root(6)
    assert g[1]==F(1,4)
    for u in [1,2,3,4]:
        b=[F(0)]*12
        for k in range(1,7):
            b[2*k-1]=4*g[k]*F(u,4)**(2*k+1)/(2*k+1)
        h=[F(1)]
        for j in range(1,len(b)):
            h.append(sum(k*b[k]*h[j-k] for k in range(1,j+1))/j)
        assert h[1]==F(u**3,192)
        for n in [8,16,32]:
            # Full integral over v <= u of exp(n*(v-u))*J is the
            # sum of the integrated monomials, j=1,...,11.
            poly=sum(a/F(n**k) for k,a in enumerate(h))
            v=4*n*n*math.asinh(math.sqrt(math.expm1((u/(4*n))**2)))-n*u
            assert math.isclose(float(poly),math.exp(v),rel_tol=1e-11)
    print('triangular change: 11 coefficients checked against direct exponential')

def sampling():
    # Signed second moment on a common two-phase law versus independent
    # phases. Sharp divisor for the sparse numerical diagnostic.
    y=[F(0),F(1)]
    B=F(1,2)-F(1,2)**2/F(1,2)
    assert B==0 and sum(y)**2/4-F(1,2)<0
    assert F(2)+F(1,2)==F(5,2)
    assert 1-((4-1)/F(4))**2==F(7,16)
    print('two-phase and threshold checks passed')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    for l in (1,2,4,8,12,32):omitted(l)
    signed()
    kernel()
    transform()
    sampling()
    stress()
    print('All finite checks passed.')

