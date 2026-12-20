"""Exact existence certificate and separation tests. Python 3, standard library."""
from fractions import Fraction as Q
from itertools import product
from math import prod

class I:
    def __init__(self, a, b=None):
        self.lo = Q(a)
        self.hi = Q(a if b is None else b)
        assert self.lo <= self.hi
    def __add__(self, x):
        x = box(x)
        return I(self.lo+x.lo, self.hi+x.hi)
    __radd__ = __add__
    def __neg__(self):
        return I(-self.hi, -self.lo)
    def __sub__(self, x):
        return self + (-x)
    def __rsub__(self, x):
        return x + (-self)
    def __mul__(self, x):
        x = box(x)
        v = [a*b for a in (self.lo,self.hi) for b in (x.lo,x.hi)]
        return I(min(v),max(v))
    __rmul__ = __mul__
    def inv(self):
        assert self.lo*self.hi > 0
        return I(1/self.hi,1/self.lo)
    def mag(self):
        return max(-self.lo,self.hi)
    def val(self):
        assert self.lo == self.hi
        return self.lo

def box(x):
    return x if isinstance(x,I) else I(x)

# First derivatives evaluated on intervals.
N = 6
class D:
    def __init__(self, x, g=None):
        self.x = box(x)
        self.g = [I(0)]*N if g is None else g
    def __add__(self, b):
        b = dual(b)
        return D(self.x+b.x,[x+y for x,y in zip(self.g,b.g)])
    __radd__ = __add__
    def __neg__(self):
        return D(-self.x,[-x for x in self.g])
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return b+(-self)
    def __mul__(self,b):
        b = dual(b)
        return D(self.x*b.x,[x*b.x+self.x*y for x,y in zip(self.g,b.g)])
    __rmul__ = __mul__
    def inv(self):
        u = self.x.inv()
        return D(u,[-x*u*u for x in self.g])

def dual(x):
    return x if isinstance(x,D) else D(x)

def spin(a,b,c):
    # Unit quaternion proportional to (1,a,b,c), scalar first.
    a,b,c = map(dual,(a,b,c))
    k = (1+a*a+b*b+c*c).inv()
    M = [[1+a*a-b*b-c*c,2*(a*b-c),2*(a*c+b)],
         [2*(a*b+c),1-a*a+b*b-c*c,2*(b*c-a)],
         [2*(a*c-b),2*(b*c+a),1-a*a-b*b+c*c]]
    return [[v*k for v in row] for row in M]

def cross(u,v):
    return [u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3)]

def dot(u,v):
    return sum(x*y for x,y in zip(u,v))

def model(q):
    a,b,c,p,r,s = [D(x,[I(int(i==j)) for j in range(N)]) for i,x in enumerate(q)]
    A,B = spin(Q(-3,2),a,b),spin(4,Q(-3,5),c)
    L = [cross(u,v) for u,v in zip(zip(*A),zip(*B))]
    def H(j,k):
        return sum(t*l[j]*l[k] for t,l in zip((r,s,-1),L))
    F = [p*A[0][j]*A[1][j]+(1-p)*B[0][j]*B[1][j] for j in range(2)]
    F.extend([H(0,0)-H(2,2),H(1,1)-H(2,2),H(0,2),H(1,2)])
    def values(M):
        return [[x.x for x in row] for row in M]
    return [x.x for x in F],[x.g for x in F],values(A),values(B),values(L)

def inverse(M):
    a = [[x.val() for x in row]+[Q(int(i==j)) for j in range(N)] for i,row in enumerate(M)]
    for i in range(N):
        j = next(j for j in range(i,N) if a[j][i])
        a[i],a[j] = a[j],a[i]
        a[i] = [x/a[i][i] for x in a[i]]
        for j in range(N):
            if j != i:
                a[j] = [x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [row[N:] for row in a]

start = list(map(Q,('0.8972656290700838','1.0609647216664728','-4.184039743521684',
                    '0.25091745443144636','147.0759191583839','13.72500053091033')))
f,j,*_ = model(start)
C = inverse(j)
center = [Q(round(10**22*(x-dot(row,f).val())),10**22) for x,row in zip(start,C)]
print('Center numerators at denominator 10^22:',*[int(10**22*x) for x in center])
rad = Q(1,10**13)
cube = [I(x-rad,x+rad) for x in center]
f,j,*_ = model(center)
C = inverse(j)
_,J,A,B,L = model(cube)
shift = max(dot(row,f).mag() for row in C)
lip = max(sum((int(i==j)-dot(row,col)).mag() for j,col in enumerate(zip(*J)))
          for i,row in enumerate(C))
assert shift < rad/4 and lip < Q(1,4)
print('Newton map: center shift < radius/4, infinity Lipschitz bound < 1/4')
assert cube[3].lo>0 and cube[3].hi<1 and cube[4].lo>0 and cube[5].lo>0
assert dot(L[0],L[0]).lo>0 and dot(L[0],L[1]).lo>0 and dot(L[1],L[2]).lo>0
print('Weights and plane tests pass')

frames = [[[x*t for x,t in zip(row,(i,j,i*j))] for row in R]
          for R in (A,B) for i,j in product((1,-1), repeat=2)]
W = [[0,-1,1,2,0,0,1,1,0], [3,32,-14,-41,12,8,1,2,9]]
for i,w in zip((0,4),W):
    vals = []
    for j,R in enumerate(frames):
        if i == j:
            continue
        u,v = [[x-y for x,y in zip(row,base)] for row,base in zip(R[:2],frames[i][:2])]
        vals.append(dot(w,[x*y for x in u for y in v]).lo)
    assert min(vals) > Q(1,20)
    print('Seed',i//4+1,': all seven separation margins > 1/20')
print('PASS (exact rational arithmetic)')
