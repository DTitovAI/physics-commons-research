"""Exact support and rank test for a neighborhood of the asymmetric eight-setting design."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from certificate import quantum
from verify_interval import directions


def rank_mod(rows, prime=1009):
    basis = {}
    for row in rows:
        row = [v % prime for v in row]
        for pivot, ref in sorted(basis.items()):
            if row[pivot]:
                factor = row[pivot]
                row[pivot:] = [(a-factor*b)%prime for a,b in zip(row[pivot:],ref[pivot:])]
        pivot = next((i for i,x in enumerate(row) if x),None)
        if pivot is not None:
            inv = pow(row[pivot],-1,prime)
            basis[pivot] = [v*inv%prime for v in row]
    return len(basis)


def feature(string):
    return [1]+[int(a == str(o)) for a in string for o in (0,2)]


def outer(a,b):
    return [x*y for y in b for x in a]


def outcome(x,a):
    v = [0]*17
    if a == 1:
        v[0],v[1+2*x],v[2+2*x]=1,-1,-1
    else:
        v[1+2*x+int(a==2)]=1
    return v


def cell(x,y,a,b):
    return outer(outcome(x,a),outcome(y,b))


def main():
    file = Path(__file__).with_name("model-complex-8-8x8-130_193.json")
    data = json.loads(file.read_text())
    h,eta=F(data["h"]),F(data["eta"])
    az,bz=directions(h,"complex")
    table=[[quantum(h*h,z,w,eta) for w in bz] for z in az]
    records=data["weights"]
    assert sum(F(w) for _,_,w in records)==1 and min(F(w) for _,_,w in records)>0
    zero=[(0,0,0,1),(0,0,1,0),(1,1,0,0)]
    for k in range(2):
        a,b,y=2+2*k,3+2*k,6+k
        zero.extend([(a,y,0,1),(b,y,0,0),(y,a,1,0),(y,b,0,0)])
    assert all(table[x][y][a][b]==0 for x,y,a,b in zero)
    ch=[a+b+c-d-e-f for a,b,c,d,e,f in zip(
        cell(0,0,0,0),cell(0,1,0,0),cell(1,0,0,0),cell(1,1,0,0),
        outer(outcome(0,0),[1]+[0]*16),outer([1]+[0]*16,outcome(0,0)))]
    equalities=[cell(*indices) for indices in zero]+[ch]
    cols=[outer(feature(a),feature(b)) for a,b,_ in records]
    assert all(sum(z*v for z,v in zip(eq,col))==0 for eq in equalities for col in cols)
    replay=[[[[F(0) for _ in range(3)] for _ in range(3)] for _ in range(8)]
            for _ in range(8)]
    for a,b,w in records:
        for x,y in product(range(8),repeat=2):
            replay[x][y][int(a[x])][int(b[y])]+=F(w)
    assert replay==table
    ranks=[rank_mod(rows) for rows in (equalities,cols)]
    assert ranks==[12,277] and sum(ranks)==289
    print(json.dumps({"independent_equalities":ranks[0],"positive_independent_strategies":ranks[1],
                      "ambient_homogeneous_dimension":289,"prime":1009,"q":str(h*h),
                      "critical_efficiency":str(eta),"replayed_cells":576},indent=2))


if __name__=="__main__":
    main()
