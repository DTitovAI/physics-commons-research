"""Exact auxiliary checks, Python 3.9+. Not a search over policies."""
from fractions import Fraction as F
from math import comb, factorial as fac

assert __debug__
def prob(n,j):
    if abs(j)>n or (n+j)%2: return F(0)
    return F(comb(n,(n+j)//2),2**n)
for n in range(1,65):
    for j in range(-n-4,n+5):
        if (n+j)%2: continue
        x,y=prob(n,j),prob(n,j+2)
        assert y-x==-(j*x+(j+2)*y)/n
        assert (j+1)*prob(n+1,j+1)/(n+1)==(j*x+(j+2)*y)/(2*n)
        if j>=0: assert x>=y
print("Binomial knot identities checked for n=1,...,64")
# log 2 = 2 atanh(1/3), bound the rest geometrically
v=2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(10))
assert F(693147,10**6)<v<v+F(9,4*3**21)<F(693148,10**6)
for t in [F(693147,10**6),F(693148,10**6)]:
    p=[(F(1,2),-t),(F(2),t)]
    M=[[1,x,x*x,x**4,x*y] for x,y in p]+[[0,1,2*x,4*x**3,1+y] for x,y in p]
    for j in range(4):
        M[j]=[F(z)/M[j][j] for z in M[j]]
        for i in range(4):
            if i!=j: M[i]=[z-M[i][j]*b for z,b in zip(M[i],M[j])]
    A,B,C,D=[row[-1] for row in M]
    assert -1<B<0 and D<0 and A+F(4,5)*B+C+3*D>F(6,1000)
print("Hermite lower bound: endpoint coefficient tests passed")
def b(j): return F(3**(2*j+3)-3,4*fac(2*j+3))
def d(j): return fac(2*j+3)//(6*(j+1))
c=[F(1)]
for i in range(1,40):
    c.append(-sum(c[i-j]*(-1)**j*b(j) for j in range(1,i+1)))
    assert c[-1]>0
def test(N,a,k):
    e=sum(c[j]*F(d(j)*comb(2*j+3,3),a**j) for j in range(1,k))
    t=sum(c[j]*b(k-j) for j in range(k))
    v=e+(k+1)*t*F(d(k),a**k)*(1+F(N*N+5*(N+1),a))**2
    return v
def coefficient(k,s):
    h=F(1)
    for i in range(k):h*=2-s+i
    # Factor at zero after removing a^(s-k-2).
    l=F(fac(2*k+4),fac(k+2))*s*(1-s)*h
    r=12*s*(1-s)*d(k)
    assert l==r*h/fac(k) and l<=(k+1)*r
    return l
assert coefficient(1,F(1,2))==45
for k in range(1,40):
    for j in range(1,32):coefficient(k,F(j,32))
assert F(9,4)*F(9,16)**8 < F(1,2)
print("Derivative identity checked, including k=1, s=1/2. Geometric bound checked at k=8.")
def record(N,old,a,k):
    v=test(N,a,k)
    assert test(N,old,k)>1 and test(N,a-1,k)>=1 and v<1
    print("N =",N,"a >=",a,"k =",k,"c <=",F(N,N+a),"criterion <",(int(v*10000)+1)*F(1,10000))
for row in [(4,30,41,1),(16,78,84,4),(64,83,92,11),(100,88,101,12),(256,107,125,13),
            (1000,144,167,16),(10000,222,254,21),(1000000,434,483,30)]:
    record(*row)

