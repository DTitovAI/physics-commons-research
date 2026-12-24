from collections import Counter
from itertools import combinations, product
def model(L):
 def add(x,k,a=1):
    z=list(x);z[k]=(z[k]+a)%L[k];return tuple(z)
 def face(x,i,j):return x,min(i,j),max(i,j)
 def edges(f):
    x,i,j=f
    return {(x,i),(x,j),(add(x,i),j),(add(x,j),i)}
 def touching(e):
    x,i=e
    return {face(add(x,j,p),i,j) for j in range(4) if j!=i for p in [0,-1]}
 for a,b in combinations(range(4),2):
    f=face((0,)*4,a,b); middle=edges(f)
    first=set();opp={};outer={}
    for e in middle:
        assert len(touching(e))==6
        for d in touching(e)-{f}:
            assert d not in first
            first.add(d)
            h,=[z for z in edges(d)-{e} if z[1]==e[1]]
            assert h not in opp and h not in middle
            opp[h]=d;outer[d]=h
    assert len(first)==20 and len(opp)==20
    assert all(edges(d)&opp.keys()=={outer[d]} for d in first)
    second=set().union(*(touching(e) for e in opp))-first
    weights=Counter()
    for d in second:
        s=edges(d)&opp.keys()
        g=sum(opp[e][1:]!=f[1:] for e in s);weights[g,len(s)-g]+=1
    assert f not in second and weights[4,0]==4 and all(g+h<4 or (g,h)==(4,0) for g,h in weights)
    yield weights
if __name__=='__main__':
 rows=Counter(tuple(sorted(z.items())) for L in product(range(4,8),repeat=4) for z in model(L))
 for k,v in rows.items():print(k,v)
 assert sum(rows.values())==1536
 for pattern,multiplicity in rows.items():
    assert multiplicity>0
    counts=dict(pattern)
    assert counts[4,0]==4
    assert all((a,b)==(4,0) or 3*a+5*b<=10 for a,b in counts)
    assert 4+sum(v for h,v in counts.items() if h!=(4,0))<=100
 print('1536 oriented torus checks passed. Weights in twelfths verified.')
 # Inspect open slabs with unwrapped time.
 def cell(temporal):
    return ((0,0,0,0),0,3 if temporal else 1)
 def shift(x,i,d):
    y=list(x)
    y[i]+=d
    return tuple(y)
 def vertices(f):
    x,i,j=f
    return [shift(shift(x,i,a),j,b) for a,b in product((0,1),repeat=2)]
 def boundary(f):
    x,i,j=f
    return [(x,i),(x,j),(shift(x,j,1),i),(shift(x,i,1),j)]
 def around(e):
    x,i=e
    return {(shift(x,j,a),min(i,j),max(i,j)) for j in range(4) if j!=i for a in (-1,0)}
 for temporal in (False,True):
    f=cell(temporal)
    need=set(boundary(f))
    for e in list(need):
        for h in around(e)-{f}:
            need.update(w for w in boundary(h) if w!=e and w[1]==e[1])
    assert len(need)==24
    touched=set().union(*(around(e) for e in need))
    end=2+int(temporal)
    for x,i in need:
        assert -2<x[3]<=shift(x,i,1)[3]<end
    for h in touched:
        v=[x[3] for x in vertices(h)]
        assert min(v)>=-2 and max(v)<=end
        assert not(min(v)==max(v) and v[0] in (-2,end))
    print('slab length',end+2,'integrated links',len(need),'full faces',len(touched))
