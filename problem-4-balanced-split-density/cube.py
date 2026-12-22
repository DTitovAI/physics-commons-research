"""Cubic lattice from two interleaved families of cubes. Python 3.9+."""
import itertools as it
import json
from pathlib import Path
D=range(3)
zero=(0,0,0)
ring=[(0,0),(1,0),(1,1),(0,1)]
def step(g,i): return tuple(x+(i==j) for j,x in enumerate(g))
def addr(g): return tuple(x//2 for x in g)+(4*(g[0]%2)+2*(g[1]%2)+g[2]%2,)
def edge(g,d):
    h=step(g,d)
    t=g[d]%2
    a=tuple((x-t)//2 for x in g)
    off=tuple((x-t)%2 for x in g)
    i=ring.index(off[:2])
    q=lambda i:a+(8+4*t+i,)
    sign=1
    if d==2: p=[(q(i),'Z')]
    else:
        j=ring.index(tuple(1-v if l==d else v for l,v in enumerate(off[:2])))
        if j!=(i+1)%4:
            assert i==(j+1)%4
            sign=-1
            i,j=j,i
        if off[2]==0: p=[(q(i),'Y'),(q(j),'X')];sign*=-1
        else: p=[(q(i),'X'),(q(j),'Y')]
    return sign,p+[(addr(g),'XY'[t]),(addr(h),'XY'[t])]
def multiply(ops):
    phase=0
    vec={}
    for sign,p in ops:
        if sign<0: phase+=2
        for key,b in p:
            a=vec.get(key)
            if a is None: vec[key]=b
            elif a==b: del vec[key]
            else:
                phase+=1 if a+b in ('XY','YZ','ZX') else -1
                vec[key]=next(s for s in 'XYZ' if s!=a and s!=b)
    assert phase%2==0
    return (-1)**((phase//2)%2),sorted(vec.items())
def put(w,**kw):
    sign,v=w
    return dict(kw,sign=sign,paulis=[list(q)+[label] for q,label in v])
def build():
    V,E,S=[],[],[]
    for g in it.product(range(2),repeat=3):
        V.append(put((1,[(addr(g),'Z')]),site=g))
        for d in D:E.append(put(edge(g,d),site=g,dir='xyz'[d]))
        for a,b in it.combinations(D,2):
            f=multiply([edge(g,a),edge(step(g,a),b),edge(step(g,b),a),edge(g,b)])
            if f[1]: S.append(put(f))
            else: assert f[0]==1
    return dict(lattice='cubic',cell=[2,2,2],qubits_per_cell=16,vertex=V,edge=E,stabilizers=S)
if __name__=='__main__':
    out=Path(__file__).resolve().parent/'submission'
    out.mkdir(exist_ok=True)
    (out/'encoding.json').write_text(json.dumps(build(),separators=(',',':'))+'\n')
