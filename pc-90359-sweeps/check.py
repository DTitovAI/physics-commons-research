"""Exact diagnostics. Run with Python 3 and assertions enabled."""
from fractions import Fraction as Q
from itertools import product
from math import comb

assert __debug__
count = 0
for a,b,c,h in product(range(-3,4),repeat=4):
    A = [[0,c,-b],[c,0,-a],[-b,-a,2*h]]
    det = sum(A[0][j]*(A[1][(j+1)%3]*A[2][(j+2)%3] -
                        A[1][(j+2)%3]*A[2][(j+1)%3]) for j in range(3))
    assert det == 2*c*(a*b-c*h)
    if c:
        assert (Q(h)-Q(a*b,c)==0) == (det==0)
    count += 1
print("determinants and regular Schur tests:", count)
# On the upper branch of a curved vertical plateau take
# f = 20+x^4+y^6 - (|z-x^2-y^3|-1/4)_+^4.
# Tilt by 4r^3 z. The maximizer for f is z=x^2+y^3+1/4+r.
def value(x,y,r,defect):
    z=x*x+y**3+Q(1,4)+r
    return 20+x**4+y**6-r**4+4*r**3*z+defect*x*y

grid = [Q(i,8) for i in range(5)]
count=0
for x,X,y,Y,r in product(grid,repeat=5):
    for defect in [0,1]:
        def g(u,v):
            return value(u,v,r,defect)
        assert g(x,y)-g(x,Y)-g(X,y)+g(X,Y)==defect*(x-X)*(y-Y)
        count += 1
print("tilted plateau rectangles including mixed-term control:",count)

# A switch to a lower slope would permit a false corner.
h=Q(1,100)
for x in grid[1:]:
    assert (min(x*x,x*x)-min(x*x,(x-h)**2))/h > 0
    assert (min(x*x,(x+h)**2)-min(x*x,x*x))/h == 0
print("downward switches caught:",len(grid)-1)

# Moment testing for V=20, d=0. On an affine beam chart the top degree is 58.
# Failure with 58 nodes tests this interpolation step only.
# It does not show that 59 beam directions are necessary.
def sample(t,k):
    return (3*t-2)**2 * (5+2*t)**k

def extrapolate(k,n):
    return sum((-1)**(n-1-i)*comb(n,i)*sample(i,k) for i in range(n))
for k in range(57):
    assert extrapolate(k,59)==sample(59,k)
assert extrapolate(56,58)!=sample(58,56)
print("moment interpolation through degree 56: 59 passes, 58 fails on top polynomial")

# A slice density may have gaps. For all signed patterns on seven gaps
# a polynomial with roots at sign transitions gives nonnegative pairing.
def integral(p,j):
    return sum(Q(c*((j+1)**(i+1)-j**(i+1)),i+1) for i,c in enumerate(p))
count=0
for pat in product([-1,0,1],repeat=7):
    if not any(pat):
        continue
    p=[next(q for q in pat if q)]
    last=p[0]
    for j,q in enumerate(pat):
        if q and q!=last:
            p=[u-j*v for u,v in zip([0]+p,p+[0])]
            p=[-c for c in p]
            last=q
    pairings=[q*integral(p,j) for j,q in enumerate(pat)]
    assert min(pairings)>=0 and sum(pairings)>0 and len(p)<=7
    count+=1
print("nonzero signed slice patterns:",count)

# Finite ghosts. All cube centers are different. For each beam the two
# sides have the same multiset of transverse centers, up to a common scale.
directions=[(0,1,i) for i in range(4)]+[(1,0,i) for i in range(4)]
centers=[[],[]]
for bits in product(range(2),repeat=8):
    center=tuple(sum(bit*16**j*directions[j][k] for j,bit in enumerate(bits)) for k in range(3))
    centers[sum(bits)%2].append(center)
assert len(set(centers[0]+centers[1]))==256
def projected(p,b):
    return tuple(sum(t*t for t in b)*a-d*sum(r*s for r,s in zip(p,b)) for a,d in zip(p,b))
for b in directions:
    assert sorted(projected(c,b) for c in centers[0]) == sorted(projected(c,b) for c in centers[1])
print("ghost pair: 128 disjoint cubes on each side, identical offsets in 8 beams")
