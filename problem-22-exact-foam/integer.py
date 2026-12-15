"""Make the eight volumes exactly equal by integral transfers. NumPy and SymPy."""
import json
from math import gcd
from itertools import chain
import numpy as np
from sympy import Matrix
from pathlib import Path
import sys
if not __debug__:raise SystemExit("Enable assertions")

def cross(a,b):
    x,y,z=a
    u,v,w=b
    return y*w-z*v,z*u-x*w,x*v-y*u
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def point(pts,c,S):
    k,*h=c
    return tuple(x+2*S*y for x,y in zip(pts[k],h))

def combination(d,delta):
    if not delta:return [0]*len(d)
    # Kernel rows enforce the transfer equation exactly. The next-to-last
    # column encourages a short representative of the required coset.
    assert delta%gcd(*d)==0
    m=len(d)
    u=2**19
    for trial in range(5):
        B=Matrix.diag(*([1]*m+[u]))
        B=B.row_join(Matrix([x*(2**55) for x in d+[-delta]]))
        for row in B.lll().tolist():
            if row[-1]==0 and abs(row[-2])==u:
                out=[int(x)*(1 if row[-2]>0 else -1) for x in row[:-2]]
                assert dot(d,out)==delta
                return out
        u*=32
    raise ValueError("No short exact correction found")

def build(flat,tri,S):
    pts=np.rint(flat*S).astype(np.int64).tolist()
    cells=[[] for _ in range(8)]
    for i,j,a,b,c,*p in tri.tolist():
        corners=[p[l:l+4] for l in range(0,12,4)]
        cells[i].append(corners)
        cells[j].append([[k,x-a,y-b,z-c] for k,x,y,z in corners[::-1]])
    def residue(cell):
        return 6*S**3-sum(dot(point(pts,x,S),cross(point(pts,y,S),point(pts,z,S)))
                         for x,y,z in cell)
    inc=[set() for _ in pts]
    adj=[set() for _ in pts]
    for k,cell in enumerate(cells):
        for f in cell:
            for v,*_ in f:
                inc[v].add(k)
                adj[v].update(c[0] for c in f)
    err=list(map(residue,cells))
    assert sum(err)==0
    print("Maximum initial discrepancy in six-volume",max(map(abs,err)))
    reserved=set()
    for i,j in [(1,2)]+[(v,0) for v in range(2,8)]:
        slopes={}
        for f in cells[i]:
            for r in range(3):
                v=f[r][0]
                if inc[v]=={i,j}:
                    a=point(pts,f[(r+1)%3],S)
                    b=point(pts,f[(r+2)%3],S)
                    slopes[v]=[s+c for s,c in zip(slopes.get(v,(0,0,0)),cross(a,b))]
        chosen=[]
        for v in sorted(slopes,key=lambda t:-dot(slopes[t],slopes[t])):
            if v in reserved:continue
            reserved.update(adj[v])
            chosen.append(v)
            ds=list(chain.from_iterable(slopes[t] for t in chosen))
            if len(chosen)>=6 and gcd(*ds)==1:break
        z=combination(ds,err[i])
        print(i,'to',j,'points',len(chosen),'gcd',gcd(*ds),'max shift',max(map(abs,z)))
        assert max(map(abs,z))<S//3000
        for l,v in enumerate(chosen):
            pts[v]=[x+w for x,w in zip(pts[v],z[3*l:3*l+3])]
        err[j]+=err[i]
        err[i]=0
        assert residue(cells[i])==err[i] and residue(cells[j])==err[j]
    assert list(map(residue,cells))==[0]*8
    assert len({tuple(x%(2*S) for x in v) for v in pts})==len(pts)
    return dict(lattice=[[2*S,0,0],[0,2*S,0],[0,0,2*S]],vertices=pts,cells=cells)

if __name__=='__main__':
    data=np.load(sys.argv[1],allow_pickle=False)
    result=build(data['p'],data['t'],2**27)
    out=Path(sys.argv[2])
    out.mkdir(parents=True,exist_ok=True)
    (out/'foam.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
