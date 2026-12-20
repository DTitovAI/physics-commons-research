"""Exact matrix checks at h=9/10, Python 3.9+ standard library."""
from fractions import Fraction as F
from itertools import product
if not __debug__:
    raise SystemExit('Run without -O')
# Hermitian Gaussian-integer matrices, realified before elimination.
def psd(terms,n,offset=0):
    m=2*n
    A=[[0]*m for _ in range(m)]
    for i in range(m):
        A[i][i]=offset
    for weight,entries in terms:
        for i,j,x,y in entries:
            A[i][j]+=weight*x
            A[i+n][j+n]+=weight*x
            A[i+n][j]+=weight*y
            A[i][j+n]-=weight*y
    assert A==[list(t) for t in zip(*A)]
    for k in range(m):
        if A[k][k]<0:
            return False
        indices=[i for i in range(k+1,m) if A[i][k]]
        if indices and not A[k][k]:
            return False
        for i in indices:
            w=F(A[i][k],A[k][k])
            for j in indices:
                A[i][j]-=w*A[k][j]
    return True
def pt(M,da,db):
    # A3 B3 followed by A2 B2 when da=3 and db=2
    def idx(i,j,r,s):return ((i*da+j)*db+r)*db+s
    def unpack(i):
        left,right=divmod(i,db*db)
        return (*divmod(left,da),*divmod(right,db))
    ans=[]
    for i,j,x,y in M:
        a,b,c,d=unpack(i)
        e,f,g,h=unpack(j)
        ans.append((idx(a,f,c,h),idx(e,b,g,d),x,y))
    return ans
def star(A,B,X,Y):
    M=[]
    for j in (1,2):
        i,k=j,3*j
        M.extend([(i,i,A,0),(k,k,B,0),(i,k,X,Y),(k,i,X,-Y)])
    return M
def kron(M,V):
    return [(4*i+a,4*j+b,x*w,y*w) for i,j,x,y in M
            for a,b,w in [(0,0,V[0]),(0,3,V[1]),(3,0,V[1]),(3,3,V[2])]]
def at_norm(terms,da,db,target):
    n=(da*db)**2
    trans=[(c,pt(A,da,db)) for c,A in terms]
    for sign in (1,-1):
        signed=[(sign*c,A) for c,A in trans]
        assert psd(signed,n,target)
    assert any(not psd([(s*c,A) for c,A in trans],n,target-1) for s in (1,-1))
P=star(361,200,190,-190)  # 561 P
V=star(1,162,-9,9)        # 561 V
E=star(380,219,190,-190)  # 580 E
assert psd([(561,E),(-580,P)],9)
assert psd([(-1,E)],9,580)
at_norm([(1,E)],3,1,380)
assert psd([(1,V)],9)
at_norm([(1,P),(1,V)],3,1,362)
assert not psd([(-1,P),(-1,V)],9,561)
assert psd([(-100,V)],9,81*561)
print('Rank-two support. Exact effect and relaxation checked on 9 dimensions.')
print('Negative control. Relaxed optimizer violates the effect ceiling.')
Q=[100,90,81]
phi=[81,-90,100]
A=kron(P,Q)
B=kron(V,phi)
T=81*561*181
assert psd([(100,B)],36)
assert psd([(-81,A),(-100,B)],36,T)
at_norm([(81,A),(100,B)],3,2,81*200*181)
print('Joint effect. Both order bounds and the two partial-transpose bounds pass on 36 dimensions.')
h=F(9,10)
w,m,a,q=F(19,29),F(362,561),F(100,181),F(200,561)
assert w==F(380,580) and m*a==q and w/m==F(10659,10498)>1
# Direct scalar checks of the two lower witness ratios.
assert 1/(1+1/(1+h))==w
h_norm=2*(2*h*h+(1-h)**2)+4*h*(1-h)
overlap=2*2*(h*(1+h)+(1-h))**2/((1+h)**2+2)
assert overlap==m*h_norm
print('Separate versus joint rate advantage = log2(10659/10498) > 0.')
