"""Exact length comparisons and floating-point tests of the implication paths."""
from fractions import Fraction as Q
from math import acos, cos, sin, sqrt, pi
if not __debug__:
    raise SystemExit("Use ordinary Python without -O")

# cos(pi/7) is a root of 8 x^3 - 4 x^2 - 4 x + 1 by the
# seventh-root identity. On x >= 4/5 the derivative is positive
# and increasing. cos(pi/7) > cos(pi/6) > 4/5.
x = Q(901,1000)
lo = Q(4,5)
assert 24*lo**2-8*lo-4 > 0 and 48*lo-8 > 0
assert 8*x**3-4*x**2-4*x+1 > 0 and x**7 < Q(1,2)
assert Q(7,5)**2 < 2 and ((2+Q(7,5))/4)**4 > Q(1,2)
print("Rational comparisons certify h=7 fails and h=8 works for p=1/3")

# f(y) = 1 + 2 cos(alpha)^7 cos(7 alpha), y=cos(alpha)^2.
def f(y):
    a,b = Q(1),y
    for _ in range(2,8):
        a,b = b,y*(2*b-a)
    return 1+2*b
low,high = Q(86,100),Q(95,100)
assert f(low)<0<f(high)
for _ in range(85):
    mid = (low+high)/2
    if f(mid)>0:
        high = mid
    else:
        low = mid
assert f(low)<=0<f(high) and high-low < Q(1,2**85)
alpha = acos(sqrt(float(low)))
assert pi/14 < alpha < pi/8
print("Root bracket width below 2^-85 in cos^2(alpha)")

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def plus(a,b,c=1):
    return [x+c*y for x,y in zip(a,b)]
def mul(A,B):
    return [[dot(r,c) for c in zip(*B)] for r in A]
def act(A,x):
    return [dot(r,x) for r in A]
def ray(v):
    d = dot(v,v)
    assert d>0
    return [[x*y/d for y in v] for x in v]
def diff(A,B):
    return max(abs(x-y) for r,s in zip(A,B) for x,y in zip(r,s))
I = [[1,0,0],[0,1,0],[0,0,1]]
def no(A):
    return [plus(r,s,-1) for r,s in zip(I,A)]
psi = [1/sqrt(3)]*3
R = list(map(ray,I))
def chain(a,angle):
    u = [(x-y/sqrt(3))/sqrt(2/3) for x,y in zip(I[a],psi)]
    w = [psi[j]*u[k]-psi[k]*u[j] for j,k in [(1,2),(2,0),(0,1)]]
    P,B = [],[]
    for j in range(8):
        z = [cos(j*angle)*x+sin(j*angle)*y for x,y in zip(u,w)]
        q = plus(psi,z,sqrt(2)*cos(angle)**j)
        P.append(ray(q))
        if j:
            B.append(ray(plus(psi,act(P[-1],psi),-1)))
    return P,B

# Each element of the path contains a PVM and the required outcome.
# On initial memory values u,v the pulled-back records are the
# logical projections with respective indices r-u and s-v.
links = sectors = 0
for a in range(3):
    P,B = chain(a,alpha)
    assert diff(R[a],P[0])<1e-13
    assert abs(dot(psi,act(R[a],psi))-1/3)<1e-13
    path = [(R,a),([no(P[0]),P[0]],1)]
    for b,p in zip(B,P[1:]):
        path.extend([([no(b),b],0),([no(p),p],1)])
    path.append((path[1][0],0))
    assert len(path)==17
    for (A,r),(C,s) in zip(path,path[1:]):
        links += 1
        for u in range(len(A)):
            for v in range(len(C)):
                M,N = A[(r-u)%len(A)],C[(s-v)%len(C)]
                assert diff(mul(M,N),mul(N,M))<1e-12
                sectors += 1
        antecedent = act(A[r],psi)
        failure = act(no(C[s]),antecedent)
        assert dot(antecedent,antecedent) >= 1/3-1e-12
        assert dot(failure,failure)<1e-24
    # A negative control. The last two rays cease to be orthogonal.
    Qs,_ = chain(a,alpha+0.01)
    bad = act(Qs[0],act(Qs[-1],psi))
    assert dot(bad,bad)>1e-8
    assert diff(mul(Qs[0],Qs[-1]),mul(Qs[-1],Qs[0]))>1e-6
assert (links,sectors)==(48,198)
print("3 paths, 48 certainty links, 198 memory-sector commutators passed within tolerance")
print("Perturbed angle breaks terminal orthogonality on all 3 paths")

# Three physical memories. Use the closing pair with an intervening
# incompatible record. The matrix identity holds on the whole input
# space. A separate calculation omits dressing to detect order errors.
from itertools import product
ix = list(product(range(3),range(2),range(2),range(2)))
def transpose(A):
    return list(map(list,zip(*A)))
def unitary(E,k):
    return [[E[i][j]*int(a[k]!=b[k]) + no(E)[i][j]*int(a[k]==b[k])
             if all(a[t]==b[t] for t in range(3) if t!=k) else 0
             for j,*b in ix] for i,*a in ix]
def readout(k):
    return [[int(a==b and a[k+1]==1) for b in ix] for a in ix]
def chainmul(*args):
    a = args[0]
    for b in args[1:]:
        a = mul(a,b)
    return a
P,B = chain(0,alpha)
U1,U2,U3 = unitary(P[7],0),unitary(B[2],1),unitary(P[0],2)
V1 = U1
V2 = chainmul(U1,U2,transpose(U1))
W2 = mul(V2,V1)
V3 = chainmul(W2,U3,transpose(W2))
W3 = mul(V3,W2)
D1,D3 = readout(0),readout(2)
H1 = chainmul(transpose(U1),D1,U1)
H3 = chainmul(transpose(U3),D3,U3)
branch = chainmul(D3,V3,V2,D1,V1)
assert diff(branch,chainmul(W3,H3,H1))<1e-12
assert diff(mul(H1,H3),mul(H3,H1))<1e-12
ready = [psi[i]*int(a==b==c==0) for i,a,b,c in ix]
bad = act(chainmul(D3,U3,U2,D1,U1),ready)
good = act(branch,ready)
assert dot(good,good)<1e-24 and dot(bad,bad)>1e-6
print("24-dimensional circuit: prefix cancellation passed, undressed control failed as expected")
