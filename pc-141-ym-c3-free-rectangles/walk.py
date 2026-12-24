"""Dirichlet/free comparison and reconstruction of signed trial currents."""
from math import sqrt,sin,cos,pi
from itertools import product
import json
def diff(x,i,d):
    return tuple(a+(j==i)*d for j,a in enumerate(x))
def network(k,R):
    V=list(product(range(-k,k+1),repeat=3))
    o,r=(0,0,0),(R,0,0)
    index={x:i for i,x in enumerate(V)}
    edges=[(x,diff(x,j,1)) for x in V for j in range(3) if x[j]<k]
    d=[int(x==o)-int(x==r) for x in V]
    def solve(free):
        E=[(index[x],index[y]) for x,y in edges]
        def mat(p):
            y=[0.0]*len(p)
            for i,j in E:
                t=p[i]-p[j]
                y[i]+=t
                y[j]-=t
            if not free:
                for i in boundary:y[i]=0.0
            return y
        boundary=[i for i,x in enumerate(V) if max(map(abs,x))==k]
        def dot(x,y):return sum(a*b for a,b in zip(x,y))
        u=[0.0]*len(d)
        v=d[:]
        p=v[:]
        for it in range(500):
            y=mat(p)
            s=dot(v,v)
            step=s/dot(p,y)
            u=[a+step*b for a,b in zip(u,p)]
            v=[a-step*b for a,b in zip(v,y)]
            t=dot(v,v)
            if t<1.e-23:break
            p=[a+t/s*b for a,b in zip(v,p)]
        assert max(abs(a-b) for a,b in zip(mat(u),d))<1.e-10
        return dict(zip(V,u)),dot(u,d)
    def modes(free):
        n=2*k+int(free)
        def vec(j,x):
            if free:
                return sqrt((2 if j else 1)/n)*cos(pi*j*(x+k+.5)/n)
            return sqrt(2/n)*sin(pi*j*(x+k)/n)
        acc=0.
        for i,j,l in product(range(0 if free else 1,n),repeat=3):
            if not (i+j+l):continue
            den=sum(4*sin(pi*a/(2*n))**2 for a in (i,j,l))
            acc+=((vec(i,0)-vec(i,R))*vec(j,0)*vec(l,0))**2/den
        return acc
    u,rf=solve(True)
    _,rd=solve(False)
    assert abs(rf-modes(True))+abs(rd-modes(False))<1.e-10 and rd<rf
    h={(i,j):u[i]-u[j] for i,j in edges}
    assert abs(sum(q*q for q in h.values())-rf)<1.e-9
    def path(x):
        y=o
        out=[]
        for j in range(3):
            for _ in range(abs(x[j])):
                z=diff(y,j,1 if x[j]>0 else -1)
                out.append((y,z))
                y=z
        assert y==x
        return out
    def back(w):return [(b,a) for a,b in reversed(w)]
    tree={tuple(sorted(path(x)[-1])) for x in V if x!=o}
    assert len(tree)+1==len(V)
    H={e:0. for e in edges}
    def count(w,q):
        assert w[0][0]==o and w[-1][-1]==r
        for i,j in w:
            if i<j:H[(i,j)]+=q
            else:H[(j,i)]-=q
    total=0.
    for edge,q in h.items():
        if edge in tree:continue
        x,y=edge
        count(path(x)+[edge]+back(path(y))+path(r),q)
        total+=q
    count(path(r),1-total)
    assert max(abs(v-H[e]) for e,v in h.items())<1.e-9
    return [k,R,round(rd,8),round(rf,8)]
def ray(R):
    # Split the slope square exactly where a floor changes.
    from fractions import Fraction as F
    from collections import defaultdict
    from math import log
    d=R//2
    cuts=sorted({F(i,l) for l in range(1,d+1) for i in range(l+1)})
    intervals=[((a+b)/2,b-a) for a,b in zip(cuts,cuts[1:])]
    edge=defaultdict(F)
    face=defaultdict(F)
    for (u,a),(v,b) in product(intervals,repeat=2):
        path=[(0,0)]
        ends=[0]
        for l in range(1,d+1):
            x,y=int(l*u),int(l*v)
            if x!=path[-1][0]:path.append((x,path[-1][1]))
            if y!=path[-1][1]:path.append((x,y))
            ends.append(len(path)-1)
        chain=defaultdict(int)
        def take(i,j,t=1):
            assert sum(abs(c-e) for c,e in zip(i,j))==1
            key=tuple(sorted((i,j)))
            chain[key]+=t if i<j else -t
            return key
        used=set()
        def step(i,j):
            e=take(i,j)
            assert e not in used
            used.add(e)
            edge[e]+=a*b
        for j in range(R):
            r=ends[min(j,R-j)]
            w=ends[min(j+1,R-j-1)]
            step((j,*path[r]),(j+1,*path[r]))
            s=1 if w>r else -1
            for i in range(r,w,s):
                step((j+1,*path[i]),(j+1,*path[i+s]))
            take((j,0,0),(j+1,0,0),-1)
            for i in range(r):
                x,y=path[i],path[i+1]
                face[(j,x,y)]+=a*b
                cycle=[(j,*x),(j,*y),(j+1,*y),(j+1,*x),(j,*x)]
                for z,t in zip(cycle,cycle[1:]):take(z,t,-1)
        assert not any(chain.values())
    E=sum(i*i for i in edge.values())
    A=sum(i*i for i in face.values())
    assert E<40 and A<=16*R*log(2+R)
    return [R,len(intervals)**2, round(float(E),7),round(float(A),7)]

print(json.dumps(dict(ray_R_cells_edge2_face2=[ray(r) for r in (3,6,9,12,16)],k_R_D_F=[network(k,r) for k,r in [(2,1),(4,1),(4,2),(6,3)]])))
