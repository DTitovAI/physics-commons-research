"""Small deterministic checks of the relocation, field and DLR identities."""
from math import exp, log, factorial, fsum
from itertools import product
from fractions import Fraction as F

def tag(wall):
    # A finite state space of total reference volume N, allowing multiplicities.
    n, m = 3, 5
    # Use an inhomogeneous symmetric array at walls, or a mean-zero circulant.
    v = [[1/(1+abs(i-j)) + (i+j)/11 if wall else
          (5*(i==j)-1)/4 for j in range(m)] for i in range(m)]
    b = [n*sum(row)/m for row in v]
    B = n*sum(b)/m
    beta = 1.7
    def H(x):
        return sum(v[a][c] for i,a in enumerate(x) for c in x[:i])-sum(b[i] for i in x)+B/2
    energy = {x:H(x) for x in product(range(m),repeat=n)}
    Z = fsum(exp(-beta*e) for e in energy.values())
    p = {x:exp(-beta*e)/Z for x,e in energy.items()}
    q = {x:fsum(p[(j,)+x[1:]] for j in range(m))/m for x in p}
    def KL(a, b):
        return fsum(a[x]*log(a[x]/b[x]) for x in p)
    def E(a):
        return fsum(a[x]*energy[x] for x in p)
    cost = E(q)-E(p)
    cor = fsum(p[x]*sum(b[i] for i in x) for x in p)/n**2
    assert abs(cost+2*E(p)/n+cor)<1e-12
    assert abs(KL(p,q)+KL(q,p)-beta*cost)<1e-12
    assert KL(p,q)>0 and KL(q,p)>0
    if wall:
        assert abs(cost+2*E(p)/n)>.1
    print('wall' if wall else 'torus', 'KL sum %.9f, relocation %.9f'%(KL(p,q)+KL(q,p),cost))

def filters():
    # Exact Vandermonde weights for the scales 1,2,3,4 (squared nodes).
    nodes = [1,4,9,16]
    weights=[]
    for a in nodes:
        c=F(1)
        for b in nodes:
            if a!=b:
                c*=F(-b,a-b)
        weights.append(c)
    for k in range(4):
        assert sum(w*a**k for a,w in zip(nodes,weights))==int(k==0)
    # Check the double subtraction on a finite circular convolution space.
    n=17
    v=[F(1,1+min(i,n-i)) for i in range(n)]
    mu=[F((i*i+1)%7) for i in range(n)]
    def conv(a,b):
        return [sum(x*b[(i-j)%n] for j,x in enumerate(a)) for i in range(n)]
    def sub(a,b):
        return [x-y for x,y in zip(a,b)]
    def h(r):
        a=[F(0)]*n
        for i,w in enumerate(weights,1):
            a[r*i%n]+=w/2
            a[-r*i%n]+=w/2
        return a
    def field(r):
        return conv(sub(v,conv(h(r),v)),mu)
    assert sum(field(1))==0
    assert sub(field(1),conv(h(3),field(1)))==sub(field(3),conv(h(1),field(3)))
    print('Signed filter moments and double subtraction exact')

def counts():
    # Two cells, exponentiated activities and pair Boltzmann factors.
    z=(F(2,3),F(3,5))
    a,b,c=F(2,5),F(3,4),F(1,2)
    def count(i,j):
        return z[0]**i*z[1]**j*a**(i*(i-1)//2)*b**(i*j)*c**(j*(j-1)//2)/(factorial(i)*factorial(j))
    for i in range(7):
        for j in range(7):
            assert (i+1)*count(i+1,j)==count(i,j)*z[0]*a**i*b**j
            assert (j+1)*count(i,j+1)==count(i,j)*z[1]*b**i*c**j
    assert 2*count(2,0)!=count(1,0)*z[0]
    print('Two-cell insertion ratios and factorial factors exact')

if __name__=='__main__':
    assert __debug__
    tag(False)
    tag(True)
    filters()
    counts()
