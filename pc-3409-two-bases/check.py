"""Exact switch certificate for PC-3409. Python 3.10+, standard library."""
from itertools import product
from fractions import Fraction as F
assert __debug__
# Upper triangles, zero-based indices. The unused entries are zero.
H_ENTRIES = [
    (0, 0, -9825948905555), (0, 12, -196981404142), (0, 18, -196981404144),
    (1, 1, -9825948905555), (1, 13, -196981404144), (1, 19, -196981404142),
    (2, 2, 23937903531039), (2, 9, -26722051076524), (2, 14, 8396320327082),
    (2, 27, -15526067033760), (3, 3, 9825948905565), (3, 15, 196981404144),
    (4, 4, 3198909663231), (5, 5, 3198909663231), (6, 6, 9118986997945),
    (7, 7, 9118986997945), (8, 8, 9825948905565), (8, 26, 196981404144),
    (9, 9, 23937903531039), (9, 14, -15526067033760), (9, 27, 8396320327082),
    (10, 10, 26662316827365), (11, 11, 26662316827365), (12, 12, -3198909663219),
    (12, 18, 751454), (12, 19, 2), (13, 13, -3198909663221),
    (13, 19, 751454), (14, 14, 7962895982451), (14, 27, -9020967621328),
    (15, 15, 3198909663233), (16, 16, 3198909663231), (17, 17, 3198909663231),
    (18, 18, -3198909663221), (19, 19, -3198909663219), (20, 20, -367630001),
    (21, 21, -367630001), (22, 22, 367630033), (23, 23, 367630035),
    (24, 24, 9118986997945), (25, 25, 9118986997945), (26, 26, 3198909663233),
    (27, 27, 7962895982451), (28, 28, 367630035), (29, 29, 367630033),
    (30, 30, -367629999), (31, 31, -367629999),
]
V_ENTRIES = [
    (0, 0, -9825948905561), (0, 6, -196981404145), (0, 9, -196981404143),
    (1, 1, 9825948905561), (1, 7, 196981404145), (2, 2, -2959920852725),
    (3, 3, 2959920852725), (4, 4, -26662316827356), (4, 13, -21003459313993),
    (5, 5, 26662316827356), (6, 6, -3198909663227), (6, 9, 751453),
    (7, 7, 3198909663227), (8, 8, 3198909663225), (9, 9, -3198909663225),
    (10, 10, -367630022), (11, 11, 367630022), (12, 12, 9118986997940),
    (13, 13, -9118986997940), (14, 14, 367630022), (15, 15, -367630022),
]
BASE = 160000000000000
P_ENTRIES = [
    (0, 0, 56066639616256), (0, 1, 40000000000000), (0, 12, 64821882166304),
    (0, 13, 9837847417888), (0, 18, -15178117833696), (0, 19, 44031730263120),
    (1, 1, 23933360383744), (1, 12, 35968269736880), (1, 13, 15178117833696),
    (1, 18, -9837847417888), (1, 19, 15178117833696), (2, 2, 70452174927456),
    (2, 9, 40000000000000), (2, 14, 69307711360448), (2, 27, 46117374042880),
    (3, 3, 9547825072544), (3, 15, 10692288639552), (4, 4, -15760266987422),
    (5, 5, -15760266987422), (6, 6, -15760266987422), (7, 7, -15760266987422),
    (8, 8, -9547825072544), (8, 26, -10692288639552), (9, 9, 9547825072544),
    (9, 14, 33882625957120), (9, 27, 10692288639552), (10, 10, -114240067616),
    (11, 11, 114240067616), (12, 12, 50628696040458), (12, 13, 10415956913792),
    (12, 18, -5621640957856), (12, 19, 40000000000000), (13, 13, -2149230015302),
    (13, 19, 5621640957856), (14, 14, 51121791435058), (14, 27, 40000000000000),
    (15, 15, -2642325409902), (16, 16, 15760266987422), (17, 17, 15760266987422),
    (18, 18, 2149230015302), (18, 19, -10415956913792), (19, 19, 29371303959542),
    (20, 20, 75233269408), (21, 21, -75233269408), (22, 22, 121573655568),
    (23, 23, -121573655568), (24, 24, 15760266987422), (25, 25, 15760266987422),
    (26, 26, 2642325409902), (27, 27, 28878208564942), (28, 28, 121573655568),
    (29, 29, -121573655568), (30, 30, -375079895328), (31, 31, 375079895328),
]
def mat(n,fn):
    return [[fn(i,j) for j in range(n)] for i in range(n)]
def unpack(n,entries):
    a=mat(n,lambda i,j:0)
    for i,j,c in entries:
        assert 0<=i<=j<n and not a[i][j] and type(c) is int
        a[i][j]=a[j][i]=c
    return a
def pd(a):
    # Fraction-free elimination. Pivots are leading principal determinants.
    z=[r[:] for r in a]
    n=len(a)
    assert all(z[i][j]==z[j][i] for i in range(n) for j in range(i))
    prev=1
    for k in range(n):
        v=z[k][k]
        assert v>0,(k,v)
        for i,j in product(range(k+1,n),repeat=2):
            q,r=divmod(v*z[i][j]-z[i][k]*z[k][j],prev)
            assert r==0
            z[i][j]=q
        prev=v
    return n
def tr(a):
    return sum(r[i] for i,r in enumerate(a))
def pair(a,b):
    return sum(x*y for row,col in zip(a,b) for x,y in zip(row,col))
def idx(i,a,j,b,f):
    return 16*i+8*a+4*j+2*b+f
def swap(i):
    return (i&24)//4+4*(i&6)+1-(i&1)
def twoswitch(i,j):
    # Twice the ideal process, target traced out.
    def mass(t):
        return [idx(0,k,k,t,0) for k in range(2)]+[idx(k,t,0,k,1) for k in range(2)]
    return sum(int(i in mass(t) and j in mass(t)) for t in range(2))
def trf(z):
    return mat(16,lambda i,j:z[2*i][2*j]+z[2*i+1][2*j+1])
def trace_output_identity(a,bit):
    for i,j in product(range(16),repeat=2):
        if (i^j)&bit:
            assert a[i][j]==0
        else:
            assert a[i][j]==a[i^bit][j^bit]
def check_switch():
    D=10**12
    lo,hi=1576026698737,1576026698743
    H=unpack(32,H_ENTRIES)
    V=unpack(16,V_ENTRIES)
    P=unpack(32,P_ENTRIES)
    W2=mat(32,twoswitch)
    assert tr(W2)==8 and BASE%2==0
    assert all(swap(swap(i))==i for i in range(32))
    assert H==mat(32,lambda i,j:H[swap(i)][swap(j)])
    assert all(V[2*i][2*j]+V[2*i+1][2*j+1]==0 for i,j in product(range(8),repeat=2))
    gap=mat(32,lambda i,j:H[i][j]-(V[i//2][j//2] if (i-j)%2==0 else 0))
    print('Witness positive difference, positive leading minors:',pd(gap))
    assert tr(H)>0 and 4*D*pair(H,W2)+lo*tr(H)<0
    print('Lower strict separation at',F(lo,D),'witness crossing',F(-4*pair(H,W2),tr(H)))
    X=mat(32,lambda i,j:16*D*P[i][j]+(hi*BASE if i==j else 0))
    Y=mat(32,lambda i,j:X[swap(i)][swap(j)])
    assert mat(32,lambda i,j:X[i][j]+Y[i][j])==mat(32,lambda i,j:BASE*(8*D*W2[i][j]+(2*hi if i==j else 0)))
    trace_output_identity(trf(X),1)
    trace_output_identity(trf(Y),4)
    print('Upper decomposition at',F(hi,D),'positive leading minors:',pd(X))
    print('Width',F(hi-lo,D))
    assert F(3,2)<F(lo,D)<F(hi,D)
    return H,V,W2

def check_margin(H,V,W2):
    # Bounds on trace norms from absolute entry sums.
    h=sum(abs(z) for row in H for z in row)
    v=sum(abs(z) for row in V for z in row)
    delta=-F(2,5)*(F(pair(H,W2),2)+F(3,16)*tr(H))
    eps=F(1,10**10)
    assert F(1,10**5)**2==eps and F(17,12)**2>2
    assert 4*(1+F(17,12))**2<24
    cost=24*(eps*h+14*v*F(1,10**5))
    assert cost<delta
    print('r=3/2: matrix separation',delta,'exceeds error budget',cost)

def check_instrument():
    # Two bases for an output qubit. Exact arithmetic in Q(sqrt(2)).
    class Q:
        def __init__(self,a,b=0):self.a,self.b=F(a),F(b)
        def __add__(u,v):
            if not isinstance(v,Q):v=Q(v)
            return Q(u.a+v.a,u.b+v.b)
        __radd__=__add__
        def __mul__(u,v):
            if not isinstance(v,Q):v=Q(v)
            return Q(u.a*v.a+2*u.b*v.b,u.a*v.b+u.b*v.a)
        __rmul__=__mul__
        def __eq__(u,v):
            if not isinstance(v,Q):v=Q(v)
            return (u.a,u.b)==(v.a,v.b)
    alpha=Q(-1,1)
    w=Q(0,F(1,2))
    g=[[Q(1),Q(0)],[Q(0),Q(1)],[w,w],[w,-1*w]]
    A=mat(4,lambda i,j:alpha*sum(x*y for x,y in zip(g[i],g[j])))
    for i,j in product(range(2),repeat=2):
        u=[0]*4
        u[i]=1
        u[2+j]=-(-1)**(i*j)
        A=mat(4,lambda k,l:A[k][l]+alpha*w*u[k]*u[l])
    for i,j in product(range(4),repeat=2):assert A[i][j]==int(i==j)
    print('Qubit two-basis completion on four Bell directions: identity')
if __name__=='__main__':
    H,V,W2=check_switch()
    check_margin(H,V,W2)
    check_instrument()
    print('PASS')
