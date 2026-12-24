"""Finite combinatorial diagnostics. No Gibbs integrals are estimated."""
from itertools import product, combinations
from collections import Counter
import json
def shift(p,i,k=1):
    return p[:i]+(p[i]+k,)+p[i+1:]
def faces(d,base):
    for x,y in combinations(range(3),2):
        z=3-x-y
        for a in product(*(range(d+(i==z)) for i in range(3))):
            p=tuple(a[i]+base[i] for i in range(3))
            yield (p,x,y), (a[z]==0 or a[z]==d)
def boundary(p,i,d):
    return any(p[j] in (0,d) for j in range(3) if j!=i)
def free(p,i,d):
    return not boundary(p,i,d) and (i!=2 or p[2]==d-1)
def curlrank(d):
    # Dyadic mod-2 diagnostic of the incidence rank. A full minor modulo 2
    # witnesses a nonzero integer determinant for the same scalar rows.
    var={}
    pivots={}
    for (p,x,y),_ in faces(d,(0,0,0)):
        row=0
        for a,i in ((p,x),(p,y),(shift(p,y),x),(shift(p,x),y)):
            if free(a,i,d):
                row^=1<<var.setdefault((a,i),len(var))
        while row:
            k=row.bit_length()
            if k not in pivots:
                pivots[k]=row
                break
            row^=pivots[k]
    assert len(var)==len(pivots)==(2*d+1)*(d-1)**2
    return len(pivots)
def glue(d,n):
    # Twice the weight of every face, including the missing half on the rim.
    a=Counter()
    for origin in product(range(0,d*n,d),repeat=3):
        for f,rim in faces(d,origin):
            a[f]+=2-int(rim)
    for f,rim in faces(n*d,(0,0,0)):
        assert a.pop(f)+int(rim)==2
    assert not a
def contour(R,T,K):
    assert K<=min(R,T)
    uses={}
    loop=set()
    planes=set()
    groups=0
    for x,D,other in ((0,R,T),(1,T,R)):
        y=1-x
        for offset in [0,other]:
            for j in range(D):
                p=shift(shift((0,0,0),x,j),y,offset)
                loop.add((p,x))
                k=min(j,D-1-j,K)//8
                if k<2:continue
                groups+=1
                for i,l in product(range(-k+1,k),repeat=2):
                    edge=(shift(shift(p,y,i),2,l),x)
                    assert edge not in uses
                    uses[edge]=(p,x)
                for i,l in product(range(-k,k+1),repeat=2):
                    for z in (y,2):
                        if (i if z==y else l)==k:continue
                        planes.add((shift(shift(p,y,i),2,l),z))
    assert planes.isdisjoint(uses)
    assert len(loop.intersection(uses))==groups
    for (p,i),group in uses.items():
        for j in range(3):
            if j==i:continue
            for k in (-1,1):
                assert uses.get((shift(p,j,k),i),group)==group
                for endpoint in (p,shift(p,i)):
                    start=endpoint if k==1 else shift(endpoint,j,-1)
                    assert (start,j) not in uses
    return groups
def shells(d,R):
    bands=Counter()
    for r in range(R,3*R//2+1):
        D=d*((r+d-1)//d)
        assert r<=D<=2*R
        bands.update(range(r,D+1))
    assert max(bands.values())<=d+1
trials=[(1,4096,1),(15,123,15),(32,96,32),(34,59,17),
        (64,64,64),(77,122,77),(45,301,40),(104,95,89)]
for d in range(2,8):
    for n in (1,2,3):glue(d,n)
    for r in (4,9,31,88):shells(d,d*r)
def selected_minor(d):
    previous=set()
    for p,i in ([( (x,y,z), i) for z in range(1,d) for i in (0,1)
               for x in range(d+1) for y in range(d+1)
               if (x,y)[i]<d and free((x,y,z),i,d)] +
               [((x,y,d-1),2) for y in range(1,d) for x in range(1,d)]):
        if i==2:
            a=shift(p,0,-1)
            face=[(a,0),(p,2),(a,2),(shift(a,2),0)]
            assert 0<a[1]<d
        else:
            a=shift(p,2,-1)
            face=[(a,i),(shift(a,i),2),(a,2),(p,i)]
            assert 0<a[1-i]<d
        support={e for e in face if free(*e,d)}
        assert support-previous=={(p,i)}
        previous.add((p,i))
    assert len(previous)==(2*d+1)*(d-1)**2
def skeleton(d,l):
    # Count on the entire cubical mesh, without using individual face counts.
    s=d*l
    edge=0
    removable=0
    for p in product(range(s+1),repeat=3):
        inner=all(0<x<s for x in p)
        aligned=[k for k in range(3) if p[k]%d==0]
        if inner and len(aligned) in (1,2):removable+=1
        for i in range(3):
            if p[i]==s or boundary(p,i,s):continue
            if any(k!=i for k in aligned):edge+=1
    f,e=3*(l-1)*l*l,3*l*(l-1)**2
    assert edge-removable==f*(d*d-1)+e
    assert edge==f*2*d*(d-1)+e*d
    # Check that omitting the residual coarse-edge variables is detected.
    if l>1:assert edge-removable>f*(d*d-1)
for d in range(2,11):
    selected_minor(d)
    for l in range(1,6):skeleton(d,l)

print(json.dumps(dict(scalar_curl_ranks=[curlrank(d) for d in range(2,11)],
  half_weight_tilings=18,triangular_cell_minors=9,skeleton_counts=45,shell_tests=24,
  slab_groups=[contour(*t) for t in trials]),sort_keys=True))

