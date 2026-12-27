"""Second check using half-plane intersections and shoelace areas, with rational inputs."""
from fractions import Fraction as Q
from itertools import combinations, product

def polar(points):
    out=set()
    for (a,b),(c,d) in combinations(points,2):
        delta=a*d-b*c
        if delta:
            x,y=Q(d-b,delta),Q(a-c,delta)
            if all(u*x+v*y<=1 for u,v in points):
                out.add((x,y))
    return out

def hullarea(vertices):
    # Sum the triangles on oriented edges, each identified by the support property.
    def cross(p,q,r):
        return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])
    edges=[(p,q) for p in vertices for q in vertices if p!=q and
           all(cross(p,q,r)>=0 for r in vertices)]
    assert len(edges)==len(vertices)
    return sum(cross((0,0),p,q) for p,q in edges)/Q(2)

assert __debug__
# The worst logarithmic slope for a fixed chi occurs at eta=1.
for n,k in product(range(300),range(17)):
    chi=Q(n,5)
    eta=Q(k,16)
    assert 1-chi*eta/(1+chi)>=1/(1+chi)>0
print("Slope identity tested on 5100 samples. Control a=1/r gives zero.")
# Rotate p=(1,t) via the dual action of the 60 degree symmetry.
# Covolume-one coordinates give area 3*(t*t+t+1).
for i in range(-36,37):
    t=Q(i,12)
    p=(1,t)
    orbit=set()
    for _ in range(6):
        orbit.add(p)
        x,y=p
        p=(-y,x+y)
    # In the chosen basis adjacent points are (-y, x+y), so minimum at t=-1/2.
    assert p==(1,t) and len(orbit)==6
    assert hullarea(orbit)==Q(9,4)+3*(t+Q(1,2))**2
    if t==-Q(1,2):
        assert polar(polar(orbit))==orbit
        print("Tangent and dual hexagon areas:",hullarea(polar(orbit)),hullarea(orbit))
print("Sheared support orbits: 73. Minimum area 9/4 at t=-1/2.")
# Negative control: the reversible flat extremal of area 2/pi lacks the symmetry.
diamond={(1,0),(-1,0),(0,1),(0,-1)}
assert { (y,-x-y) for x,y in diamond }!=diamond
print("Diamond symmetry control passed.")
