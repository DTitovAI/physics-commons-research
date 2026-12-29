"""Independent numerical and exact algebra checks for the phase reduction."""
import cmath
from itertools import product
from math import pi, sqrt
from pathlib import Path
import runpy,random
lib=runpy.run_path(str(Path(__file__).with_name('check.py')))
rng=random.Random(19263)
omega=cmath.exp(2j*pi/3)
def w(z):return (1-z*z,1j*(1+z*z),2*z)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def close(a,b):assert abs(a-b)<1e-8*(1+abs(a)+abs(b)),(a,b)
def four(t,z,sign):
    p=[dot(x,w(z)) for x in t]
    d=[dot(x,(-2*z,2j*z,2)) for x in t]
    return sum(omega**(sign*j)*d[j]*p[(j+1)%3]*p[(j+2)%3] for j in range(3))
a=[(3,-1,3),(0,-3,1),(-2,-2,-1)]
b=[(1,2,0),(-2,3,-3),(-3,-1,-2)]
def num(u):return complex(*u[0])+omega*complex(*u[1])
for j in range(240):
    z=complex(rng.uniform(-2,2),rng.uniform(-2,2))
    z1=-1/z.conjugate()
    close(dot(w(z),w(z)),0)
    for q in [a,b]:
        close(sum(num(x)*z**i for i,x in enumerate(lib['quartic'](q))),four(q,z,+1))
        for u in q:close(dot(u,w(z1)),-dot(u,w(z)).conjugate()/z.conjugate()**2)
    close(four(a,z1,1)*four(b,z,-1).conjugate(),four(b,z1,1)*four(a,z,-1).conjugate())
print("240 null, antipodal and quartic controls passed")
# Deletion of one complete orbit representative (the fixed row) leaves
# two triples. Check the real phase equations directly at a root of the first axis form.
A,B,C=a[0]
z=(C+sqrt(A*A+B*B+C*C))/(A-1j*B)
close(dot(a[0],w(z)),0)
from math import prod
u=prod(dot(x,w(z)) for x in b)
assert abs(u)>1e-6
phase=1j*u.conjugate()/abs(u)
for t in (a,b):
    for k in range(3):
        q=prod(dot(t[(k+i)%3],w(z)) for i in range(3))
        close((phase*q).real,0)
print("six correlations vanish on the two original orbits in rotated coordinates")
# Computational basis GHZ with relative phases +i and -i. Compute the
# two diagonal and the two coherence terms of every joint probability.
def prob(row,signs,phase):
    accum=[1,1,1,1]
    for (x,y,z),e in zip(row,signs):
        h=e/sqrt(x*x+y*y+z*z)
        entries=((1+z*h)/2,(1-z*h)/2,(x-1j*y)*h/2,(x+1j*y)*h/2)
        accum=[u*v for u,v in zip(accum,entries)]
    return (accum[0]+accum[1]+phase*accum[2]+phase.conjugate()*accum[3])/2
for j in range(50):
    x,y=rng.randrange(1,10),rng.randrange(1,10)
    row=((x,y,2*j-13),(x,-y,j*j-1),(1,0,j+5))
    signs=list(product([-1,1],repeat=3))
    for s in signs:close(prob(row,s,1j),prob(row,s,-1j))
    close(sum(prob(row,s,1j) for s in signs),1)
    moved=(row[0],row[1],(1,1,j+5))
    assert prob(moved,signs[0],1j)!=prob(moved,signs[0],-1j)
print("400 joint probabilities agree, all 50 altered controls distinguish the two states")
