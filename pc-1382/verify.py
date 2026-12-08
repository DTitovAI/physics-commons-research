"""PC-1382. Exact rational certificate, Python 3.9+, standard library."""
from fractions import Fraction as F
from math import comb, lcm
from collections import defaultdict

# Polynomials in u=E/2 and y=(12s-9)/7. Coefficients keyed by exponent pair.
class Poly(dict):
    def __init__(self,p):
        super().__init__(p if isinstance(p,dict) else {(0,0):F(p)})
    def __add__(self,b):
        a=Poly(self)
        for k,v in Poly(b).items(): a[k]=a.get(k,0)+v
        return a
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,b):return self+-Poly(b)
    def __rsub__(self,b):return Poly(b)+-self
    def __mul__(self,b):
        d=defaultdict(F)
        for (i,j),c in self.items():
            for (m,n),v in Poly(b).items():d[i+m,j+n]+=c*v
        return Poly({k:v for k,v in d.items() if v})
    __rmul__=__mul__
    def __pow__(self,n):
        t=Poly(1)
        for _ in range(n):t=t*self
        return t
    def du(self):return Poly({(i-1,j):i*c for (i,j),c in self.items() if i})
    def val(self,x,y):return sum(c*x**i*y**j for (i,j),c in self.items())

u,y=Poly({(1,0):F(1)}),Poly({(0,1):F(1)})
s=(9+7*y)*F(1,12)
x=4*u**2
v=1-u**2
D=x*(x-2)**2-s*x*(x-2)*(x-1)+s**2*(x-1)**2
# Independent check of the surface denominator and of the edge behaviour.
def equal(a,b):return not any((a-b).values())
assert equal(D,x*(x-2-s*(x-1)*F(1,2))**2+s**2*v*(x-1)**2)
assert equal(Poly({(0,j):sum(c for (i,k),c in D.items() if k==j)
                   for j in range(3)}),(4-3*s)**2)
assert D.du().val(1,1)==-32 and D.val(1,1)==0
# R=pi*rho_f. N/B = R^2+(dR/dE)^2. E=2u.
C=F(8,5)*s
J=-5*u*D-v*D.du()
N=C**2*(v**5*D**2+F(1,4)*v**3*J**2)
B=D**4
assert equal(4*N,C**2*(4*v**5*D**2+v**3*(5*u*D+v*D.du())**2))
assert D.val(0,0)==F(9,16) and N.val(0,0)/B.val(0,0)==F(32,15)**2
# N and B are put in a common bidegree Bernstein basis on [0,1]^2.
p,q=(max(key[k] for a in (N,B) for key,c in a.items() if c) for k in (0,1))
def net(a):
    d=[[F() for _ in range(q+1)] for _ in range(p+1)]
    for (i,j),c in a.items():
        if not c:continue
        z=c/(comb(p,i)*comb(q,j))
        for k in range(i,p+1):
            for h in range(j,q+1):d[k][h]+=z*comb(k,i)*comb(h,j)
    return d
na,ba=net(N),net(B)
scale=lcm(*(c.denominator for a in (na,ba) for row in a for c in row))
def as_int(a):return [[int(c*scale) for c in row] for row in a]
def split_rows(t):
    # de Casteljau at 1/2, both children scaled by 2^(row degree).
    left,right=[],[]
    for row in t:
        l,r=[],[]
        while row:
            k=len(row)-1
            l.append(row[0]<<k)
            r.append(row[-1]<<k)
            row=[a+b for a,b in zip(row,row[1:])]
        left.append(l)
        right.append(r[::-1])
    return left,right
def trs(a):return list(zip(*a))
def halved(T,axis):
    if axis==1:return split_rows(T)
    return [trs(b) for b in split_rows(trs(T))]
def boxes(a,b,axis,depth):
    if depth==0:
        yield a,b
        return
    for aa,bb in zip(halved(a,axis),halved(b,axis)):
        yield from boxes(aa,bb,axis,depth-1)
def upper(a,b):
    # Upward rounding of each Bernstein ratio to the next multiple of 2^-24.
    mx=0
    for row,den in zip(a,b):
        for c,d in zip(row,den):
            assert d>=0 and (d or c<=0)
            if d and (c<<24)>mx*d:mx=((c<<24)+d-1)//d
    return mx
def certify(ds,du):
    totals=[]
    for a,b in boxes(as_int(na),as_int(ba),1,ds):
        totals.append(sum(upper(m,n) for m,n in boxes(a,b,0,du)))
    bound=F(2*max(totals),2**(du+24))
    print("Bernstein bidegree",p,q,"boxes",2**ds,"x",2**du)
    print("Upper bound for I^2 =",bound,"strip",totals.index(max(totals)))
    return bound
def moments():
    # Auxiliary floating check from the resolvent continued fraction.
    # Compare the f spectral moments with direct finite chain walks.
    from math import pi, sqrt, cos, sin
    n=4096
    worst=0.
    for a in (3/4, .8, 1, 5/4, 1.33, 4/3):
        accum=[0.]*6
        for j in range(n):
            theta=pi*(j+.5)/n
            energy=2*cos(theta)
            tail=complex(cos(theta),-sin(theta))
            g0=1/(energy-1/(energy-1/(energy-a*tail)))
            w=-2*g0.imag*sin(theta)/n*(energy**2-4)**2/10
            for k in range(6):accum[k]+=w*energy**(2*k)
        g=[-3/sqrt(10),0.,1/sqrt(10)]+[0.]*13
        z=g[:]
        edge=[1.,1.,sqrt(a)]+[1.]*(len(g)-4)+[0.]
        def hop(v):
            return [edge[i-1]*v[i-1]+edge[i]*v[(i+1)%len(v)] for i in range(len(v))]
        for v0 in accum:
            worst=max(worst,abs(v0-sum(m*n0 for m,n0 in zip(z,g))))
            z=hop(hop(z))
    assert worst<1.e-9
    print('Auxiliary check of 36 spectral moments through order 10 passed.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without optimization')
    moments()
    z=certify(4,6)
    assert z==F(1519925751,268435456) and z<F(25,4)
    assert 2*F(1,5)*F(5,2)==F(3,2)*F(4,15)*F(5,2)==1
    assert F(1,2)/(F(1,4)*F(4,27)/2)==27
    print("Uniform I < 5/2. Uncentered |U| <= 1/5. Centered |U| <= 4/15.")
    print('PASS')
