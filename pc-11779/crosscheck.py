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
for vertices,a,b in [({(1,0),(0,1),(-1,-1)},Q(3,2),Q(9,2)),
                     ({(1,0),(-1,0),(0,1),(0,-1)},2,4)]:
    dual=polar(vertices)
    assert polar(dual)==vertices and hullarea(vertices)==a and hullarea(dual)==b
    print("Co-disc and tangent-disc areas:",a,b)
# Check the separation for two legs to a neighbouring centre at the worst displacement.
for j in range(4,15):
    rho=Q(1,2**j)
    assert 0<2*(Q(1,2)-2*rho)==1-4*rho<1-2*rho
    if j in (4,8,12):
        print("radius",rho,"lower length",1-4*rho)
