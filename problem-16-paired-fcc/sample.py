"""Exact finite certificate at m=5 with strictly positive weights on every edge."""
import json
from pathlib import Path
from verify import plus, sub, one, occupied, N, O, D, product
m=5
P=2*m
def wrap(x):
    return tuple(a%P for a in x)
def edge(a,b):
    d=sub(b,a)
    if d in D:return (wrap(a),d)
    assert sub(a,b) in D
    return (wrap(b),sub(a,b))
def main():
    pts=[x for x in product(range(P),repeat=3) if occupied(x,m)]
    ids={v:i for i,v in enumerate(pts)}
    assert len(pts)==N(m)
    w={(x,d):sum(one(x,plus(x,d),i,m) for i in range(3)) for x in pts for d in D if wrap(plus(x,d)) in ids}
    count=0
    for x,d in list(w):
        if w[x,d]:continue
        for t in D+[sub(O,v) for v in D]:
            if sub(t,d) not in D and sub(d,t) not in D:continue
            ring=[plus(x,v) for v in (d,t,sub(t,d),sub(O,d),sub(O,t),sub(d,t))]
            if not all(wrap(v) in ids for v in ring):continue
            rim=[edge(ring[i-1],ring[i]) for i in range(6)]
            if min(w[e] for e in rim)<2:continue
            for v in ring:w[edge(x,v)]+=1
            for e in rim:w[e]-=1
            count+=1
            break
        assert w[x,d]>0
    F=[[0]*3 for x in pts]
    totals=[0]*6
    contacts=[]
    for (x,d),a in w.items():
        assert a>0
        y=plus(x,d)
        i,j=ids[x],ids[wrap(y)]
        contacts.append([i,j,*(v//P for v in y),a])
        totals[D.index(d)]+=a
        for k in range(3):
            F[i][k]+=a*d[k]
            F[j][k]-=a*d[k]
    assert F==[[0]*3 for x in pts] and totals==[288*m**3]*6
    obj=dict(dim=3,gram=[[1+int(i==j) for j in range(3)] for i in range(3)],
             lattice=[[P*int(i==j) for j in range(3)] for i in range(3)],centers=pts,contacts=contacts)
    root=Path(__file__).resolve().parent/'submission'
    root.mkdir(exist_ok=True)
    (root/'packing3d.json').write_text(json.dumps(obj,separators=(',',':'))+'\n')
    print('spheres',len(pts),'contacts',len(contacts),'wheels',count,'smallest weight',min(w.values()),'per-direction weight',totals[0])
if __name__=='__main__':main()
