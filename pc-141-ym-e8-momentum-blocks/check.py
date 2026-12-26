"""Finite exact and floating tests (Python standard library). No Wilson trajectory is simulated."""
from fractions import Fraction as F

def transpose(A):
    return [list(t) for t in zip(*A)]

def multiply(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in transpose(B)] for r in A]

def add(A,B,h):
    return [[a+h*b for a,b in zip(r,s)] for r,s in zip(A,B)]

def trace(A):
    return sum(r[i] for i,r in enumerate(A))

def power(A,m):
    out=[[int(i==j) for i in range(len(A))] for j in range(len(A))]
    for _ in range(m):
        out=multiply(out,A)
    return out

def diag(*x):
    return [[v*int(i==j) for j,v in enumerate(x)] for i in range(len(x))]

for d in (3,7,100,1000):
    p=F(1,2)+F(1,d)
    m=2*p-1
    v=p*(1-m)**2+(1-p)*(-1-m)**2
    assert (1-m)**2==(1/p-1)*v
for ratio,price in [(F(2),F(9)),(F(4),F(25,9))]:
    c=(ratio+1/ratio)/2-1
    w=-1/c
    assert abs(w)+abs(1-w)==price and 1+w*c==0
print("saturation on four doublets and exact costs 9, 25/9")

# Noncommuting source, exact comparison with the top slope at finite degree.
Y=diag(F(1),F(1,2))
X=[[F(-2,3),F(1,2)],[F(1,2),F(2,3)]]
assert multiply(X,Y)!=multiply(Y,X)
for s in (-1,1):
    for h in (F(1,5),F(1,20)):
        A=add(Y,X,s*h)
        for n in (2,6,12,30):
            u=trace(power(A,n))
            l=trace(power(Y,2*n))/trace(power(Y,n))
            assert u/l>=(1+s*h*X[0][0])**n
            B=power(A,n//2)
            assert u==sum(x*x for row in B for x in row)
            # Sum over every ordered marked subset at small degree.
            if n<=6:
                total=0
                for bits in range(2**n):
                    D=diag(1,1)
                    count=0
                    for i in range(n):
                        bit=(bits>>i)&1
                        D=multiply(D,X if bit else Y)
                        count+=bit
                    total+=trace(D)*(s*h)**count
                assert total==u
        if h==F(1,5):assert u/l < (1+s*h*X[0][0]+F(1,10))**n
print("signed finite enclosure and ordered marked products verified")

# The rational analog of the positive-kernel model with t=1-1/N^2.
for N in (2,3,5,8):
    t=1-F(1,N*N)
    P=[[F(1,N)]*N for _ in range(N)]
    I=diag(*([1]*N))
    J=diag(1,*([0]*(N-1)))
    S=add(P,add(I,P,-1),t)
    D=power(S,N)
    assert all(x>0 for row in S for x in row)
    assert trace(D)==1+(N-1)*t**N
    assert trace(multiply(D,J))/trace(D)==F(1,N)
    assert multiply(J,P)!=multiply(P,J)
    assert multiply(multiply(P,J),P)==[[F(1,N*N)]*N for _ in range(N)]
    assert multiply(multiply(P,S),P)==P
    assert 1-trace(multiply(D,P))/trace(D)>0
    # Averaging a translation on each seam recovers the sandwich trace.
    U=[[[int((i-j-a)%N==0) for j in range(N)] for i in range(N)] for a in range(N)]
    Q=[multiply(multiply(J,D),u) for u in U]
    assert sum(trace(multiply(A,B)) for A in Q for B in Q)/N**2==F(1,N*N)
    assert trace(multiply(multiply(J,J),P))==F(1,N)
print("positive-kernel cyclic projection, independent seams, missing offset checked")
for k in (1,3,100):
    b=[(-1)**n*F(2*(n-1),k*(2*n-1)) for n in (10,11)]
    assert b[1]<0<b[0] and max(map(abs,b))<=F(2,k)
print("outer smallness and alternating inner readings separated")

# Sandwich estimates, noncommuting rational matrices, r=2 and higher.
for j in (1,2,6):
    L=multiply(multiply(power(Y,j),X),power(Y,j))
    L2=multiply(multiply(power(Y,j),L),power(Y,j))
    R=trace(power(Y,2*j))**2/trace(power(Y,4*j))
    # Y is diag(1,1/2). For our two by two L, absolute eigenvalues
    # are bounded above by the row norm, below by the largest diagonal.
    for r in (2,4,12):
        A=trace(power(L2,r))/trace(power(Y,(4*j+1)*r))
        assert A*R>=max(abs(L2[i][i]) for i in range(2))**r
        assert A<=R*max(sum(map(abs,row)) for row in L)**r
print("three blank lengths, noncommuting sandwiches and three marked orders")

# Exact moment lists, not numerical solutions of the contraction problem.
# Lists of even/odd parity have matching power sums through l. The all-ones
# matrix divided by d plays the role of the constant projector.
for l in (2,3,4):
    lists=[[F(t,2**(l+1)) for t in range(2**(l+1))
            if bin(t).count("1")%2==parity] for parity in (0,1)]
    d=len(lists[0])
    P=[[F(1,d)]*d for i in range(d)]
    S=add(P,add(diag(*([1]*d)),P,-1),F(9,10))
    def word(vals,gaps):
        A=diag(*vals)
        W=diag(*([1]*d))
        for g in gaps:
            W=multiply(multiply(W,A),power(S,g))
        return trace(W)
    for count in range(1,l+1):
        gaps=[i*i for i in range(count)]
        assert word(lists[0],gaps)==word(lists[1],gaps)
    assert word(lists[0],[0]*(l+1))!=word(lists[1],[0]*(l+1))
print("exact equal moments imply equal ordered traces, next order separates")

from math import sqrt, pi, sin, cos, cosh, exp, ceil, log
for l,v in [(2,5),(4,12),(6,3),(10,10),(16,8)]:
    J=ceil(16*l*l*exp(v))
    d=J*l+1
    ts=[(i+.5)*pi/l for i in range(l)]
    u=[0.0]*l
    for iteration in range(14):
        rhs=[]
        for k in range(1,l+1):
            rem=sum((cos(k*(t+x))-cos(k*t)+k*x*sin(k*t))/k for t,x in zip(ts,u))
            rhs.append((cosh(k*v/l)-1)/(k*J)+rem)
        u=[sum(sin(k*t)*rhs[k-1]*(2 if k<l else 1)/l for k in range(1,l+1)) for t in ts]
        assert max(map(abs,u))<1/(4*l*l)
    x=cosh(v/l)
    first=[(2+cos(t))/(2+x) for t in ts]
    second=[(2+cos(t+z))/(2+x) for t,z in zip(ts,u)]
    mean=(2+1/d)/(2+x)
    for k in range(1,l+1):
        a=(J*sum(y**k for y in first)+(3/(2+x))**k)/d
        b=(J*sum(y**k for y in second)+1)/d
        assert abs(a-b)<1e-14
        if k==1: assert abs(a-mean)<1e-14
    assert max(abs(y-mean) for y in first+[3/(2+x)])<1-mean
    print("floating moment check order",l,"v",v,"log dimension",round(log(d),3))

# Wilson proof controls. Check that the *reciprocal* averaging factor
# is positive definite without any dependence on floating-point rounding.
def positive_definite(M):
    a=[row[:] for row in M]
    for i in range(len(a)):
        if a[i][i]<=0:return False
        for j in range(i+1,len(a)):
            for k in range(i+1,len(a)):
                a[j][k]-=a[j][i]*a[i][k]/a[i][i]
    return True

roots=[F(1),F(8,9),F(2,3),F(1,10)]
for n in (2,3,4,11,30):
    avg=[[sum(x**(2*i)*y**(2*(n-1-i)) for i in range(n))/n for y in roots]
         for x in roots]
    target=[[(a*b)**(n-1) for b in roots] for a in roots]
    phi=[[x/y for x,y in zip(p,q)] for p,q in zip(target,avg)]
    assert positive_definite(phi)
    assert all(r[i]==1 for i,r in enumerate(phi))
    assert not positive_definite([[1/x for x in r] for r in phi])
    assert all(y*z==x for p,q,r in zip(target,avg,phi) for x,y,z in zip(p,q,r))
print("reciprocal shift average positive definite, inverse fails, odd/even padding")

# Even trace of the alternating product with a non-self-adjoint insertion.
S=diag(F(1),F(3,4))
A=[[F(0),F(-1)],[F(2),F(1,2)]]
terms=[multiply(multiply(power(S,j),A),power(S,2-j)) for j in range(3)]
K=[[sum(M[i][j] for M in terms)/3 for j in range(2)] for i in range(2)]
from itertools import product
def total(Ms):
    T=diag(F(1),F(1))
    for M in Ms:T=multiply(T,M)
    return trace(T)
v=sum(total([transpose(x),y,transpose(z),w]) for x,y,z,w in product(terms,repeat=4))/81
assert v==trace(power(multiply(transpose(K),K),2))
assert v!=trace(power(K,4))
print("all 81 placements with alternating adjoints and wrong-adjoint control")

# Laplace transform of the shifted y^7 density. Its integer moments on
# u=exp(-y) include an input-dependent factor, even on bounded bands.
from math import factorial
for h in (0,.25,1.5):
    for j in (1,2,4):
        # Independent midpoint quadrature, truncated far into the tail.
        dy=.005
        val=sum(max(0,(k+.5)*dy-h)**7*exp(-j*(k+.5)*dy)
                for k in range(12000))*dy/factorial(7)
        assert abs(val*j**8-exp(-j*h))<2e-12
        if h:assert abs(val*j**8-1)>.1
    a,b=h+.5,h+3
    assert ((b-h)**8-(a-h)**8)/factorial(8)>0
print("nine shifted Laplace moments and wrong zero-energy control")

# Direct Gram trace square versus momentum participation. Counting sites
# instead gives the wrong rank when all mass is in one Fourier mode.
from cmath import exp as cexp
for N in (5,8,21):
    for weights in [[1]+[0]*(N-1),[1]*N,[k*k+1 for k in range(N)]]:
        a=[w/sum(weights) for w in weights]
        G=[sum(w*cexp(2j*pi*p*x/N) for p,w in enumerate(a)) for x in range(N)]
        tr2=N*sum(abs(x)**2 for x in G)
        assert abs(tr2/N**2-sum(w*w for w in a))<1e-12
        if a[0]==1:assert abs(N*N/tr2-1)<1e-12
print("spatial Gram participation, concentrated and distributed momentum cases")
