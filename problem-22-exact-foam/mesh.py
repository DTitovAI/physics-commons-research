"""Exact periodic construction in mesh.md. Coordinates are integers in units 1/131072.
Use python3 mesh.py --faces to print the oriented faces of the cell at zero.
"""
from collections import Counter,defaultdict
from math import isqrt
from fractions import Fraction as Q
import json,sys
if not __debug__:raise SystemExit("Enable assertions")

S=131072
knots=[(10515,0),(11523,1690),(12627,3439),(13836,5264),(15162,7181),
       (16614,9205),(18206,11350),(19950,13635),(21862,16074),(23956,18685),
       (26251,21488),(28766,24503),(31522,27752),(34542,31259),(37851,35049),
       (41478,39152),(45452,43598),(49806,48421),(54578,53657),(59806,59347),
       (65536,65536)]
def plus(*args):return tuple(map(sum,zip(*args)))
def times(t,v):return tuple(t*z for z in v)
def minus(u,v):return plus(u,times(-1,v))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    x,y,z=a
    u,v,w=b
    return y*w-z*v,z*u-x*w,x*v-y*u
def normal(f):
    a,b,c=f
    return cross(minus(b,a),minus(c,a))

east,north,up=(1,0,0),(0,1,0),(0,0,1)
sides=[east,north,times(-1,east),times(-1,north)]
corners=[plus(sides[j],sides[(j+1)%4]) for j in range(4)]
def vtx(v,r,h):return plus(times(r,v),times(h,up))
def build(points):
    assert 0<points[0][0] and points[0][1]==0 and points[-1]==(S//2,S//2)
    assert all(a<b and 0<=x<y for (a,x),(b,y) in zip(points,points[1:]))
    tiling=[]
    def panel(i,j,q):
        q=list(dict.fromkeys(q))
        assert 3<=len(q)<=4
        assert dot(normal(q[:3]),minus(q[-1],q[0]))==0
        for k in range(1,len(q)-1):
            f=(q[0],q[k],q[k+1])
            if dot(normal(f),minus(j,i))<0:f=f[::-1]
            assert dot(normal(f),minus(j,i))>0
            for a,b,g in [(i,j,f),(j,i,f[::-1])]:
                tiling.append((minus(b,a),tuple(minus(p,times(S,a)) for p in g)))
    panel(up,times(-1,up),[times(points[0][0],w) for w in corners])
    for (a,x),(b,y) in zip(points,points[1:]):
        for i,v in enumerate(sides):
            l,r=corners[i-1],corners[i]
            for t in (1,-1):
                panel(times(t,up),v,[vtx(l,a,t*x),vtx(r,a,t*x),vtx(r,b,t*y),vtx(l,b,t*y)])
            panel(v,sides[(i+1)%4],[vtx(r,a,-x),vtx(r,b,-y),vtx(r,b,y),vtx(r,a,x)])
    return tiling

def bounds(faces):
    oriented=Counter()
    partners=Counter()
    vol6=0
    lo=0
    vertices=set()
    links=defaultdict(dict)
    scale=10**18
    for j,f in faces:
        assert sum(j)%2==0
        area=normal(f)
        lo+=isqrt(dot(area,area)*scale**2)
        vol6+=dot(f[0],area)
        partners[j,tuple(sorted(f))]+=1
        for k,a in enumerate(f):
            b,c=f[(k+1)%3],f[(k+2)%3]
            assert b not in links[a]
            links[a][b]=c
            vertices.add(a)
            oriented[a,b]+=1
    assert all(v==1 and oriented[b,a]==1 for (a,b),v in oriented.items())
    for j,f in faces:
        target=tuple(sorted(minus(v,times(S,j)) for v in f))
        assert partners[times(-1,j),target]==1
    for at,g in links.items():
        v=next(iter(g))
        seen=set()
        while v not in seen:
            seen.add(v)
            v=g[v]
        assert v==next(iter(g)) and len(seen)==len(g)
    assert len(vertices)-len(oriented)//2+len(faces)==2
    assert vol6==12*S**3
    lower=Q(lo,2*S*S*scale)
    upper=Q(lo+len(faces),2*S*S*scale)
    # Cube inequalities avoid taking a floating cube root.
    assert lower**3>4*Q(534299600,10**8)**3
    assert upper**3<4*Q(534299602,10**8)**3
    print(len(faces),"oriented triangles,",len(vertices),"vertices, volume 2.")
    print("Closed edge cycles, vertex links and translated face pairs verified.")
    print("5.34299600 < full area / volume^(2/3) < 5.34299602.")

def encode(faces):
    periods=[(S,S,0),(0,S,S),(S,0,S)]
    index={}
    def corner(p):
        x,y,z=p
        shift=((x+y-z)//(2*S),(y+z-x)//(2*S),(x+z-y)//(2*S))
        assert max(map(abs,shift))<=3
        base=minus(p,plus(*(times(a,g) for a,g in zip(shift,periods))))
        u,v,w=base
        assert all(0<=t<2*S for t in (u+v-w,v+w-u,u+w-v))
        k=index.setdefault(base,len(index))
        return [k,*shift]
    cell=[[corner(p) for p in f] for _,f in faces]
    vs=list(index)
    for cs,(_,f) in zip(cell,faces):
        assert tuple(plus(vs[i],*(times(a,g) for a,g in zip(c,periods)))
                     for i,*c in cs)==tuple(f)
    return dict(lattice=periods,vertices=vs,cells=[cell])

if __name__=="__main__":
    faces=build(knots)
    if sys.argv[1:]==["--benchmark"]:
        print(json.dumps(encode(faces),separators=(",",":")))
    elif sys.argv[1:]==["--faces"]:
        print(json.dumps(dict(scale=S,periods=[[1,1,0],[0,1,1],[1,0,1]],faces=faces)))
    else:bounds(faces)
