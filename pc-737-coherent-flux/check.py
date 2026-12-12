"""Independent rational checks of the scales in the two proofs and of the tube coordinates."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions are required")

def add(*terms):
    return tuple(sum(row) for row in zip(*terms))

def scale(t, a):
    return tuple(v*a for v in t)

# Each tuple holds powers of (M,Z). Reconstruct layer integration rather
# than insert the displayed interpolation exponent.
M, Z = (F(1), F(0)), (F(0), F(1))
def layer(a,p):
    h0 = add(M,scale(add(Z,scale(M,-1)),a))
    assert 2 < p < 2+2/a
    first = add(scale(M,2),scale(h0,p-2))
    second = add(scale(M,2/a),scale(Z,2),scale(h0,p-2-2/a))
    assert first == second and sum(first)==p
    return first

b=F(1,3)
mass=2-(1-b)/2
a=3-mass
cube=layer(a,3)
ell=add(M,scale(Z,-1))
near=add(cube,scale(ell,b))
far=add(scale(M,3),scale(ell,mass-3+b))
assert near==far==(2,1)
print('moving tube: ball',mass,'cubic',*cube,'near M,Z',*near,'far M,Z',*far)

b=F(2,5)
c=1/(1+b)
a=1+c/2
assert a==2-c*(b+F(1,2)) and F(3,2)-c*b<=a
dual=F(1,2)-b/3
p=2/(1-dual)
stretch=add(M,scale(layer(a,p),2/p))
assert sum(stretch)==3
young=stretch[0]/(2-stretch[1])
assert p==F(60,19) and stretch[1]==F(209,210) and young==F(421,211)<2
print('line: smoothing',a,'p',p,'stretch Z',stretch[1],'Young Y',young)

# Check the divergence of the pinch in cylindrical physical coordinates
# (radius,angle,height), allowing arbitrary derivatives of the profile.
n=0
for h,hp,x,y,chi,dx,dy in product([F(1,9),F(1,2),F(2)],[-1,0,2],
        [F(-1,3),F(1,4)],[F(-2,5),F(1,6)],[-2,0,1],[-3,1],[0,2]):
    r=10+h*x
    radial=hp*(chi+x*dx)/(r*h**3)
    angular=-hp*(2*chi+x*dx+y*dy)/(r*h**3)
    vertical=hp*(chi+y*dy)/(r*h**3)
    assert radial+angular+vertical==0
    n+=1
print('cylindrical divergence: exact identities',n)

# The graph construction has a closed flux and permits smooth sign changes.
# At the narrow section, compute the two exponents from volume and amplitude.
for b in (F(1,10),F(1,4),F(1,3)):
    V=(1-b)+2
    norm2=V-4
    grad2=V-6
    lower=V+3-6-3+b
    upper=norm2+grad2/2
    assert lower==-3 and (lower<upper)==(b<F(1,3))
    assert 1-norm2/2==(3+b)/2
    print('pinch gamma',b,'powers: positive integral',lower,'M^2 Z',upper)

# Angular estimate in a chart with signs of the two longitudinal components free.
checked=0
for x,y,z,u,v,w in product(range(-2,3),repeat=6):
    if z*w==0:continue
    cross2=(y*w-z*v)**2+(z*u-x*w)**2+(x*v-y*u)**2
    slopes=(F(x,z)-F(u,w))**2+(F(y,z)-F(v,w))**2
    assert slopes*(z*w)**2+(x*v-y*u)**2==cross2
    checked+=1
print('slope identity incl. sign reversals:',checked)
print('PASS: algebra and scale checks only')
