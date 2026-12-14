"""Rational certificate for a uniform exclusion in the separated Couette bounds.
Python 3.9+, standard library. The only square roots use upward integer rounding.
"""
from fractions import Fraction as Q
from math import lcm, isqrt
from functools import reduce

R = Q(50089,100)
K = Q(755737,10**6)
B = Q(161952,10**6)
coefs = [-216540823,-463063166,166619674,-165911360,102068900,54517358,
         -20573460,3415419,-8192622,-4931779,1649177,475193,211670,146734,
         -99367,-28486,6193,-2452,2328,1180,-523,-86,-4,-33]

# Fixed-point enclosures: each endpoint is divided by T.
T = 10**110
def up(a,b):
    assert b>0
    return -((-a)//b)

class Ball:
    def __init__(self,a,b=None):
        if b is not None:
            self.lo,self.hi=a,b
        else:
            v=Q(a)*T
            self.lo=v.numerator//v.denominator
            self.hi=self.lo+(v.denominator!=1)
        assert self.lo<=self.hi
    def __add__(self,o):
        if not isinstance(o,Ball): o=Ball(o)
        return Ball(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self): return Ball(-self.hi,-self.lo)
    def __sub__(self,o): return self+(-o)
    def __rsub__(self,o): return o+(-self)
    def __mul__(self,o):
        if not isinstance(o,Ball): o=Ball(o)
        a,b=self.lo,self.hi
        c,d=o.lo,o.hi
        z=a*c,a*d,b*c,b*d
        return Ball(min(z)//T,up(max(z),T))
    __rmul__=__mul__
    def inv(self):
        if self.hi<0: return -(-self).inv()
        assert self.lo>0
        return Ball(T*T//self.hi,up(T*T,self.lo))
    def __truediv__(self,o): return self*(o if isinstance(o,Ball) else Ball(o)).inv()
    def display(self):
        p=T//10**10
        return '[%d, %d] x 10^-10'%(self.lo//p,up(self.hi,p))
    def below(self,o): return self.hi < Ball(o).lo
    def above(self,o): return self.lo > Ball(o).hi
    def abelow(self,o): return max(-self.lo,self.hi)<Ball(o).lo

def atan_inv(m):
    s=sum(Q((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(90))
    return Ball(s)+Ball(0,1)*1  # first omitted 5^-181/181 < 10^-110
pi=16*atan_inv(5)-4*atan_inv(239)
k=pi*2000/1659
assert pi.above(Q(31415,10000)) and pi.below(Q(31416,10000))

# Polynomials in x=2y, y in [-1/2,1/2], derivatives with respect to y.
def add(a,b):
    c=[Q(0)]*max(len(a),len(b))
    for t in (a,b):
        for j,v in enumerate(t): c[j]+=v
    return c
def scale(a,z): return [z*v for v in a]
def diff(a): return [2*j*a[j] for j in range(1,len(a))]
def mul(a,b):
    c=[Q(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        if u:
            for j,v in enumerate(b):
                if v: c[i+j]+=u*v
    return c
def integral(a): return sum(a[j]/(j+1) for j in range(0,len(a),2))
def dot(a,b): return integral(mul(a,b))
def norm2(a,b): return dot(a,a)+dot(b,b)
P=[[Q(1)],[Q(0),Q(1)]]
for j in range(1,len(coefs)-1):
    P.append(add(scale([Q(0)]+P[j],Q(2*j+1,j+1)),scale(P[j-1],Q(-j,j+1))))
U=[mul(p,[1,0,-2,0,1]) for p in P]
def wave(a):
    return reduce(add,[scale(U[i],Q(coefs[i],10**9)) for i in range(a,len(U),2)])
f,g=wave(0),wave(1)
a,b=diff(f),diff(g)
c,d=diff(a),diff(b)
H=add(mul(a,g),scale(mul(b,f),-1))  # <u_x u_y>_x / k
k2=k*k
power=-k*integral(H)
diss=norm2(c,d)+2*k2*norm2(a,b)+k2*k2*norm2(f,g)
energy=power-diss/R
print('production',power.display(),'viscous numerator',diss.display())
print('growth',energy.display(),'minus K*B',(energy-K*B).display())
assert energy.above(K*B)

# A clamped stream function of frequency j*k is real even + i real odd.
# Count positive pivots for production + K*mass - dissipation/R.
def inertia(j,n=18):
    h=k*j
    h2=h*h
    h4=h2*h2
    D=[diff(z) for z in U[:n]]
    A=[diff(z) for z in D]
    M=[]
    for i in range(n):
        row=[]
        for t in range(i+1):
            if (i-t)%2:
                e,o=(i,t) if i%2==0 else (t,i)
                v=h*(dot(U[e],D[o])-dot(D[e],U[o]))/2
            else:
                m=dot(U[i],U[t])
                l=dot(D[i],D[t])
                v=(h2*m+l)*K-(h4*m+2*h2*l+dot(A[i],A[t]))/R
            row.append(v)
        M.append(row)
    count=0
    for i in range(n):
        pivot=M[i][i]
        assert pivot.lo>0 or pivot.hi<0
        count+=int(pivot.lo>0)
        for r in range(i+1,n):
            z=M[r][i]/pivot
            for t in range(i+1,r+1):
                M[r][t]=M[r][t]-M[t][i]*z
    return count

counts=[inertia(j) for j in range(1,6)]
assert (36*pi*pi/R).below(K)
print('positive inertia by harmonic',counts,'real dimension >=',6+2*sum(counts))
assert 6+2*sum(counts)>40

# Stress against mean sine modes. Integrate twice by parts recursively.
def cosine(poly,j):
    h=j*pi
    q=h.inv()*h.inv()
    def step(p):
        if len(p)<2:return Ball(0)
        r=diff(p)
        boundary=(-1)**j*sum(r)-sum(r[::2])+sum(r[1::2])
        return q*(boundary-step(diff(r)))
    return step(poly)
for j in range(1,17):
    z=2*k*cosine(H,j)
    assert z.abelow(B), (j,z.display())
    if j%2==0:print('shear',j,z.display())
assert sum(H)==0 and sum(H[::2])==sum(H[1::2])
# Cauchy bound for all higher modes after one integration by parts.
tail=(4*k2*dot(diff(H),diff(H)))/(17*17*pi*pi)
print('shear >=17, squared bound',tail.display())
assert tail.below(B*B)

# Upper bound on integral min(1,4*k*wall_distance) |F F'' - F'^2 + 0.64| / 4,
# by Cauchy on disjoint cells of length 1/N in y.
A=add(add(mul(f,c),scale(mul(g,d),-1)),add(mul(b,b),scale(mul(a,a),-1)))
A=add(A,[Q(64,100)])
J=add(add(mul(f,d),mul(g,c)),scale(mul(a,b),-2))
S=add(mul(A,A),mul(J,J))
primitive=[Q(0)]+[q/(2*(i+1)) for i,q in enumerate(S)]
N=512
den=lcm(*(v.denominator for v in primitive))*N**(len(primitive)-1)
raw=[v*den/N**j for j,v in enumerate(primitive)]
assert all(q.denominator==1 for q in raw)
ints=[q.numerator for q in raw][::-1]
def value(x):
    s=0
    for z in ints:s=s*x+z
    return s
acc=0
t=value(-N)
for j in range(1,N+1):
    z=value(-N+2*j)
    assert z>=t
    weight=min(Q(1),Q(1515,100)*Q(min(j,N+1-j),N))
    assert (4*k).below(Q(1515,100))
    acc+=weight*(1+isqrt((z-t)*N*10**24//den))
    t=z
upper=acc/(4*N*10**12)
print('second harmonic upper',Ball(upper).display())
assert upper<B
print('PASS  Re >=',R,'K =',K,'B =',B)
# Converse for the single-field criterion. In y, let F_j'' = P_j(2y)
# for j>=2. Represent Legendre series as sparse dicts.
from math import factorial
R0=Q(50088,100)
K0=Q(755749,10**6)
d1=Q(63536,10**5)
d2=K0-d1
N0=32
TAY=30
stop=N0+TAY+4
def primitive_y(d):
    z={}
    for j,s in d.items():
        assert j>=1
        a=s/(2*(2*j+1))
        z[j+1]=z.get(j+1,0)+a
        z[j-1]=z.get(j-1,0)-a
    return z
def multiply_x(d):
    z={}
    for j,s in d.items():
        z[j+1]=z.get(j+1,0)+s*Q(j+1,2*j+1)
        if j:z[j-1]=z.get(j-1,0)+s*Q(j,2*j+1)
    return z
def pair(d,e):
    return sum((z*e[i]/(2*i+1) for i,z in d.items() if i in e),Q(0))
def times_shear(d):
    z={}
    for j in range(TAY+1):
        if j%2==0:
            for t,a in d.items(): z[t]=z.get(t,0)+a*taylor[j//2]
        d=multiply_x(d)
    return z
taylor=[]
pi2=pi*pi
z=Ball(1)
for j in range(0,TAY+1,2):
    taylor.append(z*((-2*d1+2*d2*2**j)*(-1)**(j//2)/factorial(j))+(j==0))
    z=z*pi2
err=Q(2,10**9)
assert (2*K0*Q(63,10)**32/factorial(32))<err
assert 2*pi.hi*10 < 63*T
# For n>=7 use |q|/2 <= 1/2+K0 in either form (including the mass shift).
assert ((7*k)*(7*k)/R0).above(Q(1,2)+K0)
assert (49*pi*pi/R0).above(K0)
# For the high Legendre block j>=N0 both forms are at most -beta ||F''||^2.
a0=Q(1,2*N0-1)
b0=a0/(2*N0-3)
beta=Q(1,1000)
assert (6*k).below(23)
assert 3*23*a0*b0+K0*(a0*a0+23**2*b0*b0)<1/R0-beta
DD={j:{j:Q(1)} for j in range(2,stop)}
D={j:primitive_y(v) for j,v in DD.items()}
F={j:primitive_y(v) for j,v in D.items()}
WF={j:times_shear(v) for j,v in F.items()}
unweighted={}
weighted={}
for i in range(2,N0):
    for j in range(i,stop):
        if (i-j)%2:
            m,l=(i,j) if i%2==0 else (j,i)
            for target,H0 in [(unweighted,F),(weighted,WF)]:
                target[i,j]=(pair(D[l],H0[m])-pair(D[m],H0[l]))/2
        else:
            unweighted[i,j]=weighted[i,j]=(pair(F[i],F[j]),pair(D[i],D[j]),pair(DD[i],DD[j]))
def count_bound(n,coef,shift):
    h=k*n
    h2=h*h
    h4=h2*h2
    def entry(i,j):
        if i>j:i,j=j,i
        v=coef[i,j]
        if (i-j)%2:return h*v
        m,l,d=v
        return (l+h2*m)*shift-(h4*m+2*h2*l+d)/R0
    low=range(2,N0)
    hi=range(N0,stop)
    matrix=[[entry(i,j) for j in range(2,i+1)] for i in low]
    # Exact upper Schur bound after completing squares against the high block.
    for t in hi:
        col=[entry(i,t) for i in low]
        for i,u in enumerate(col):
            if not (u.lo or u.hi):continue
            v=u*((2*t+1)/beta)
            for j in range(i+1):
                matrix[i][j]=matrix[i][j]+v*col[j]
    count=0
    for i,row in enumerate(matrix):
        pivot=row[i]
        assert pivot.lo>0 or pivot.hi<0
        count+=int(pivot.lo>0)
        for j in range(i+1,len(matrix)):
            z=matrix[j][i]/pivot
            for t in range(i+1,j+1):
                matrix[j][t]=matrix[j][t]-z*matrix[t][i]
    return count
plain=[count_bound(n,unweighted,K0) for n in range(1,7)]
penalized=[count_bound(n,weighted,err/2) for n in range(1,7)]
print('upper counts per phase at',R0,plain,penalized)
assert 6+2*sum(plain)<=40
assert sum(penalized)==0
print('PASS  single-field obstruction impossible through',R0)
