"""Exact rational checks of the interface and tail argument. Standard library."""
from fractions import Fraction as F
from itertools import product
if not __debug__:
    raise ValueError("Enable assertions")

def transpose(m):
    return list(zip(*m))

def mul(x, y):
    return [[sum(a*b for a,b in zip(row,col)) for col in transpose(y)] for row in x]

def determinant(M):
    if len(M)==1:
        return M[0][0]
    return sum((-1)**j * a * determinant([r[:j]+r[j+1:] for r in M[1:]])
               for j,a in enumerate(M[0]))

# The factors e^1 and pi^2/4 have upper bounds 11/4 and 3, respectively
# (geometric tail of the exponential series and pi < 22/7).
N = 32
eb = F(11,4)
assert 1+1+F(1,2)+F(1,6)+F(1,24)*F(5,4)<eb
assert F(22,7)**2/4<3
assert N+eb+F(1,2)<36 and N+eb<35
assert F(N*N,2)+(N+1)*eb+F(1,4)<612
margin=10000-3*(612+36*35)
assert margin>0
assert max(F(2,N),F(1,N-1))==F(1,16)
print("Schur complement exceeds",margin)
print("Fan coefficient at most 1/16")

def interface(b,j,t,a,z,p,f,v,L):
    # b,j on the circle. t stands for the angular speed.
    # a=e'', z=g'', f=phi, L=e+v*p. Treat the input jets independently.
    db,dj=-t*j,t*b
    assert b*b+j*j==1 and t*t<3
    S=10000-t*t*b*L+t*t*j*p*f
    assert S>margin
    x=db*v-dj*f
    y=dj*p
    # Jacobian of (X,y) with respect to (v,u,y).
    T=[[3+b,-j*z,x],[-j*a,3,y],[0,0,1]]
    # Derivative of the ordinary entropy gradient in the same variables.
    J=[[a,0,0],[0,z,0],[-a*x,-z*y,S]]
    H=mul(transpose(T),J)
    assert H==[list(r) for r in transpose(H)]
    assert H[0][2]==H[1][2]==0 and H[2][2]==S
    assert all(determinant([row[:i] for row in H[:i]])>0 for i in (1,2,3))
    det=determinant(T)
    assert det>=5 and (6+b)**2-4*det==b*b+4*j*j*a*z>0
    # Chain rule from the direct entropy to its physical derivatives.
    grad=[-p,f,db*L-dj*p*f]
    assert mul([grad],T)[0]==[-(3+b)*p-j*a*f,3*f+j*p*z,db*(L-v*p)+dj*p*f]

circle=[(F(-1),F(0))]
for s in (-5,-2,-1,0,1,2,5):
    circle.append((F(1-s*s,1+s*s),F(2*s,1+s*s)))
count=0
for (b,j),a,z,p,f,v,L in product(circle,[F(1),F(1,10**10)],[F(1),F(1,8)],
                                  [F(1,99),F(35)],[-34,0,34],[-500,7],[-611,611]):
    interface(b,j,F(11,7),a,z,p,f,v,L)
    count+=1
print("Exact rational interface jets",count)

# Fan differentiated at rational slopes on both sides, independently of
# the absolute value of the logarithm. Center and outer traces are analytic.
for n in range(1,501):
    for sign in (-1,1):
        x=sign*F(n,1001)
        c=abs(x)
        dv=-sign/(c*(1-c))
        du=1/(1-c)
        dp=-c*c*dv
        assert -x*dv-du==0 and -x*du+dp==0
        assert 0<=du<=2 and abs(dp)<=1
        assert -x*(-dp)-c*c*du==0 and -x*du-(-dp)==0
print("Fan and dual transport checks",1000)

# State supplied by the incoming transport. Use units in which A0=1.
for t in (F(2,3),F(7,8),F(9,8),F(7,5)):
    x0=-t/3
    incoming=3 if -1<x0<F(-1,3) else -3
    assert F(incoming,3)==(1 if t>1 else -1)
for time_der,space_der,W,f in product([-7,0,13],repeat=4):
    assert (3*W+f)*time_der+W*(space_der-3*time_der)==f*time_der+W*space_der
print("Inflow orientation and shear identity passed")
