"""Exact rational two-sided Hermite interpolation certificate. Python >=3.9."""
from fractions import Fraction as F
from math import comb, gcd, lcm, factorial, isqrt
from functools import lru_cache
from itertools import zip_longest

NODES = tuple(F(x,1000) for x in
              (4097,10999,15804,24290,28080,35100,43200,50470,62990))

# Arrays of coefficients, constant first.
def add(u,v):
    return [a+b for a,b in zip_longest(u,v,fillvalue=0)]
def scale(u,k):
    return [k*x for x in u]
def mul(u,v):
    z=[0]*(len(u)+len(v)-1)
    for i,a in enumerate(u):
        if a:
            for j,b in enumerate(v):
                z[i+j]+=a*b
    return z
def at(u,x):
    v=0
    for a in reversed(u):
        v=x*v+a
    return v
def diff(u):
    return [i*u[i] for i in range(1,len(u))]
def divide(u,v):
    # Exact division by a monic polynomial.
    assert v[-1]==1
    q=[0]*(len(u)-len(v)+1)
    r=u[:]
    for i in reversed(range(len(q))):
        c=q[i]=r[i+len(v)-1]
        for j,a in enumerate(v):
            r[i+j]-=c*a
    assert all(x==0 for x in r)
    return q
def prod(polys):
    u=[1]
    for p in polys:
        u=mul(u,p)
    return u
def transpose(mat):
    return list(zip(*mat))
def dot(a,b):
    assert len(a)==len(b)
    return sum(x*y for x,y in zip(a,b) if x and y)
def matmul(M,N):
    nt=transpose(N)
    return [[dot(row,col) for col in nt] for row in M]
def inverse(M):
    n=len(M)
    A=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(M)]
    for i in range(n):
        assert A[i][i]
        A[i]=scale(A[i],F(1)/A[i][i])
        for j in range(n):
            if j!=i:
                A[j]=add(A[j],scale(A[i],-A[j][i]))
    return [row[n:] for row in A]

def laguerre(n):
    # L_n^(1/2)(2x) with binomial coefficients generated backwards.
    a=[0]*(n+1)
    a[n]=F((-2)**n,factorial(n))
    for j in reversed(range(n)):
        a[j]=a[j+1]*F(-(j+1)*(2*j+3),4*(n-j))
    return a

@lru_cache(None)
def operators(nodes):
    d=4*len(nodes)
    ops=[]
    for p in [0,1]:
        V=[laguerre(i)+[0]*(d-1-i) for i in range(p,d,2)]
        M=[[at(f,z) for f in V] for z in nodes]+[[at(diff(f),z) for f in V] for z in nodes]
        I=inverse(M)
        assert matmul(M,I)==[[int(i==j) for i in range(len(I))] for j in range(len(I))]
        ops.append(matmul(transpose(V),I))
    # These matrices map values and derivatives to twice the even/odd parts.
    return ops

@lru_cache(None)
def columns(nodes,h):
    D=prod(([z,1] for z in nodes for _ in range(2)))
    W=prod(([-z,1] for z in nodes for _ in range(2)))
    values=[]; deriv=[]
    for z in nodes:
        g=divide(D,[z,1])
        values.append(scale(g,z**(-h)))
        dg=add(scale(g,-h/z),scale(divide(g,[z,1]),-1))
        deriv.append(scale(dg,z**(-h)))
    E,O=operators(nodes)
    A,B=(matmul(M,values+deriv) for M in (E,O))
    P=[scale(add(x,y),F(1,2)) for x,y in zip(transpose(A),transpose(B))]
    Q=[scale(add(x,scale(y,-1)),F(1,2)) for x,y in zip(transpose(A),transpose(B))]
    out=[]
    for i,c in enumerate(D):
        v=P[i] if i<len(P) else []
        w=P[i-1] if i else []
        loss=add([c],scale([0]*h+add([0]+v,w),-1))
        R=divide(loss,W)
        S=divide(Q[i],W) if i<len(Q) else [0]
        out.append((c,R,S))
    return out

def integ(f):
    d=lcm(*(x.denominator for x in f))
    c=[int(a*d) for a in f]
    b=gcd(*c) or 1
    return [a//b for a in c]
def nonneg(f,depth=0):
    # Homogeneous Bernstein coefficients up to positive binomial factors.
    if all(x>=0 for x in f):
        return 1
    if f[0]<0 or f[-1]<0 or depth>=24:
        raise ArithmeticError(('negative or unresolved',depth))
    n=len(f)-1
    g=[sum(f[i]*comb(n-i,j-i) for i in range(j+1)) for j in range(n+1)]
    h=[sum(f[i]*comb(i,j) for i in range(j,n+1)) for j in range(n+1)]
    return nonneg(g,depth+1)+nonneg(h,depth+1)
def check_shapes():
    counts=[]
    for h in (0,1):
        for i,(d,r,s) in enumerate(columns(NODES,h)):
            assert d>0
            for name,f in [('real',r),('dual',s)]:
                try:
                    counts.append(nonneg(integ(f)))
                except ArithmeticError as e:
                    raise ArithmeticError((h,i,name)) from e
    print('shape tests and leaf count',len(counts),sum(counts),flush=True)

def interval_test(f,z):
    # Map [0,z] to the nonnegative half-line by x=z*y/(1+y).
    a=integ([c*z**i for i,c in enumerate(f)])
    n=len(a)-1
    return nonneg([sum(a[i]*comb(n-i,j-i) for i in range(j+1)) for j in range(n+1)])

def short_pairs():
    z=NODES[0]
    H=prod([[-k,1] for k in NODES[1:] for j in (1,2)])
    V=mul([1+z,-1],H)
    tests=[]
    rows=columns(NODES,0)
    for j,K,c in [(1,4,F(23,100)),(2,2,F(36,1000))]:
        prev=[0]
        for d,r,s in rows:
            p=(None,r,s)[j]
            poly=add(mul(V,add(p,scale(prev,F(1,K)))),[-c*d])
            tests.append(interval_test(poly,z))
            prev=p
    assert F(23,100)/(z+F(1,2))*F(8,9)>F(44,1000)
    lo,hi=F('1.12247'),F('1.14197')
    assert lo**6>2 and hi**2*F('3.141593')<z
    assert sum(z**i/factorial(i) for i in range(25))+2*z**25/factorial(25)<61
    area=4*F('3.14159')**2*lo**4*(hi-lo)**3/hi**3
    assert area>F('0.000312')
    assert area*F('0.068')/61>F('0.00000034')
    assert area*F('0.080')/61>F('0.00000040')
    print('short-pair tests and leaf count',len(tests),sum(tests),flush=True)

if __name__=='__main__':
    assert __debug__
    check_shapes()
    short_pairs()
