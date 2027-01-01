"""44-site witness. Run with Python 3, assertions enabled, in this directory."""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
from collections import Counter

def base(i,j):
    return Q(2*i+j,3), Q(j-i,3)

def tri(i):
    return base(i,0), base(i+1,0), base(i,1)

def split(p):
    return tuple(t%1 for t in p), tuple(int(t//1) for t in p)

def centre(points, weights):
    return tuple(sum(t*w for t,w in zip(coords,weights))/sum(weights)
                 for coords in zip(*points))

def sides(T):
    a,b,c=T
    return ((a,b),(b,c),(c,a))

# Negative test built into each reduction: a wrongly ordered list of
# representatives would give the wrong twist coefficients.
def twist():
    coeff=[Q(0)]*8
    for h,k in product([0,1],repeat=2):
        for spin in product([-1,1],repeat=3):
            def s(p):
                q,(j,l)=split(p)
                return spin[index[q]] * (-1 if (h*j+k*l)%2 else 1)
            f=[sum(s(a)*s(b) for a,b in sides(tri(i))) for i in range(3)]
            v=Q(1 if h or k else -1,16)
            for m in range(8):
                w=v
                for i in range(3):
                    if m>>i&1: w*=f[i]
                coeff[m]+=w
    assert coeff==[1,0,0,-3,0,-3,-3,0]
    print("twist coefficients",*[int(t) for t in coeff])

vertex=[]
index={}
edges=[]
def locate(p):
    q,s=split(p)
    if q not in index:
        index[q]=len(vertex)
        vertex.append(list(map(str,q)))
    return index[q],s

def edge(a,b):
    i,x=locate(a)
    j,y=locate(b)
    edges.append(dict(u=i,v=j,shift=[r-l for l,r in zip(x,y)]))

def star(T,branches):
    o=centre(T,[1,1,1])
    for a in T: edge(a,o)
    for (a,b),child in zip(sides(T),branches): fill((a,b,o),child)

def fill(T,cap):
    if cap==0: return
    if cap==1:
        star(T,[])
        return
    inner=[]
    for i,(a,b) in enumerate(sides(T)):
        # Any common inset strictly between 0 and 1/3 works here.
        p=centre([a,b,T[(i+2)%3]],[3,3,1])
        edge(a,p)
        edge(b,p)
        inner.append(p)
    for a,b in sides(inner): edge(a,b)
    if cap!=3: star(inner,cap)

tree=((1,3,3),(1,3,(0,0,0)),(3,3,3))
for i in range(3):
    for a,b in sides(tri(i)): edge(a,b)
twist()
fill(tri(0),tree)
fill(tri(1),1)
deg=Counter(v for e in edges for v in [e["u"],e["v"]])
assert len(vertex)==len(deg)==44 and len(edges)==132 and max(deg.values())==9
print("vertices",len(vertex),"bonds",len(edges),"degrees",sorted(Counter(deg.values()).items()))
out=Path("submission")
out.mkdir(exist_ok=True)
(out/"network.json").write_text(json.dumps(dict(schema=1,q_budget=9,vertices=vertex,edges=edges,
    precision_bits=80),separators=(',',':'))+'\n')
