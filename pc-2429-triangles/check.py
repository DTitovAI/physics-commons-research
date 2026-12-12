"""Exact algebra checks. No external libraries."""
from fractions import Fraction as Q
from itertools import product
if not __debug__: raise SystemExit("Enable assertions")
# Store gradient as [[a,b/sqrt(3)],[c/sqrt(3),d/3]] in the physical orthonormal basis.
def strains(a,b,c,d):
    L=a
    F=(a+b+c+d)/4
    G=(a-b-c+d)/4
    assert F-G==(b+c)/2
    assert (F+G-2*L)/3==(d/3-a)/2
    assert c==(F-G)+(c-b)/2
    return L,F,G
V=list(map(Q,range(-4,5)))
for a,b,c,d in product(V,repeat=4):strains(a,b,c,d)
print('strain identities:',len(V)**4)
count=0
# xi = (i,j/sqrt(3)), velocity = (u,v/sqrt(3)). Divide the common factor i = sqrt(-1) out.
for i,j,u,v in product(V,repeat=4):
    if not (i or j):continue
    S=(3*i*i-j*j)/(3*i*i+j*j)
    T=6*i*j/(3*i*i+j*j)  # sqrt(3) times second symbol
    assert S*S+T*T/3==1
    a,b,c,d=i*u,j*u,i*v,j*v
    L,F,G=strains(a,b,c,d)
    assert S*(F-G)+T*(F+G-2*L)/3==(c-b)/2
    count+=1
for c2,d in [(0,Q(-2,3)),(Q(1,3),Q(1,3)),(Q(1,3),Q(1,3))]:
    assert c2+d*d==Q(4,9)
print('nonzero wave tests:',count)
# Up and down triangles of the unit mesh. Projected velocities use the dual edge basis.
def val(m,n):return Q(3*m*m+2*n*n+3*m*n+5*n-1),Q(7*m-3*n*n*n+m*n)
def diff(x,y):return (y[0]-x[0],y[1]-x[1])
def proj(w,j):return (w[0],(w[0]+w[1])/2,(-w[0]+w[1])/2)[j]
def face(p,e,f):
    # Vertices at origin, e, f (or at the opposite ends of both reversed edges).
    a,c=diff(p,e)
    b,d=diff(p,f)
    b=2*b-a
    d=2*d-c
    l=strains(a,b,c,d)
    assert l==(proj(diff(p,e),0),proj(diff(p,f),1),proj(diff(e,f),2))
for i,j in product(range(-7,8),repeat=2):
    o,x,y,z=val(i,j),val(i+1,j),val(i,j+1),val(i+1,j+1)
    face(o,x,y)
    face(z,y,x)
print('affine face tests:',450)
def stencil(U,i,j):
    A=lambda i,j:U(i,j)[0]
    B=lambda i,j:(U(i,j)[0]+U(i,j)[1])/2
    def D(H,i,j):return H(i+1,j)-H(i,j)
    def E(H,i,j):return H(i,j+1)-H(i,j)
    P=lambda i,j:D(A,i,j)
    F=lambda i,j:E(B,i,j)
    R=lambda i,j:B(i,j+1)-A(i,j+1)-B(i+1,j)+A(i+1,j)
    z=lambda i,j:U(i,j)[1]
    assert z(i+2,j)-2*z(i+1,j)+z(i,j)==D(P,i,j)-2*E(P,i,j)+2*D(F,i,j)-2*D(R,i,j)
for x,y,t in product(range(-1,4),range(-1,3),range(2)):
    def impulse(i,j):
        return tuple(Q(int((x,y,t)==(i,j,z))) for z in (0,1))
    stencil(impulse,0,0)
print('Pointwise two-distance identity verified on all 40 coordinate impulses.')
print('All exact checks passed.')
