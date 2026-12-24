"""Exact network identities, generator normalization and separation of arrays."""
from fractions import Fraction as Q
from itertools import product, combinations, combinations_with_replacement
import json, math

# Eight unnormalized Hermitian generators. Each pair contributes the
# symmetric and imaginary antisymmetric off-diagonal generators.
c=[Q(0)]*3
for a,b in combinations(range(3),2):
    for _ in range(2):
        c[a]+=Q(1,2)
        c[b]+=Q(1,2)
for diag in [(1,-1,0),(1,1,-2)]:
    for a in range(3):
        c[a]+=Q(diag[a]**2,sum(x*x for x in diag))
assert c==[Q(8,3)]*3

def nbr(x,a,d):
    y=list(x)
    y[a]+=d
    return tuple(y)
def key(x):
    return tuple(sorted(map(abs,x)))
def network(k):
    # Solve on orbits then check at every site without symmetry reduction.
    keys=list(combinations_with_replacement(range(k),3))
    idx={x:i for i,x in enumerate(keys)}
    n=len(keys)
    rows=[]
    for i,x in enumerate(keys):
        r=[Q(0)]*(n+1)
        r[i]=Q(6)
        r[-1]=Q(i==0)
        for a,d in product(range(3),[-1,1]):
            y=key(nbr(x,a,d))
            if y in idx:
                r[idx[y]]-=1
        rows.append(r)
    for i in range(n):
        v=rows[i][i]
        assert v>0
        rows[i]=[z/v for z in rows[i]]
        for j in range(n):
            if j!=i and rows[j][i]:
                rows[j]=[x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    def val(x):
        return rows[idx[key(x)]][-1] if key(x) in idx else Q(0)
    energy=Q(0)
    for x in product(range(-k,k+1),repeat=3):
        if max(map(abs,x))<k:
            assert sum(val(x)-val(nbr(x,a,d)) for a,d in product(range(3),[-1,1]))==int(x==(0,0,0))
        for a in range(3):
            if x[a]<k:
                energy+=(val(x)-val(nbr(x,a,1)))**2
    assert energy==val((0,0,0))
    return energy

def geometry(N,m,n,k):
    assert 2*max(m,n)<N and min(m,n)>4*k
    tests={}
    contour=set()
    for axis,t,s in [(0,m,n),(1,n,m)]:
        for side,i in product([0,s],range(t)):
            p=[0]*4
            p[axis]=i
            p[1-axis]=side
            e=(tuple(p),axis)
            contour.add(e)
            if 2*k<=i<t-2*k:
                tests[e]=len(tests)
    assert len(tests)==2*(m+n)-16*k
    faces={}
    for (p,a),j in tests.items():
        for off in product(range(1-k,k),repeat=3):
            x=list(p)
            for i,r in zip([i for i in range(4) if i!=a],off):
                x[i]=(x[i]+r)%N
            assert (tuple(x),a) not in contour or tuple(x)==p
            for h in range(4):
                if h==a:
                    continue
                for d in [0,-1]:
                    y=tuple(v%N for v in nbr(x,h,d))
                    face=(y,min(a,h),max(a,h))
                    assert faces.setdefault(face,j)==j
    return len(faces)

values=[network(k) for k in range(1,7)]
assert values[0]==Q(1,6) and all(x<y for x,y in zip(values,values[1:]))
for k,exact in enumerate(values,1):
    modes=[2*(1-math.cos(math.pi*r/(2*k))) for r in range(1,2*k,2)]
    center=math.fsum(1/sum(z) for z in product(modes,repeat=3))/k**3
    assert abs(center-float(exact))<1.e-13
    assert abs(center*3-float(exact)*float(c[0]))>1.e-2
print(json.dumps(dict(casimir=str(c[0]),diagonal=list(map(str,values)),
                      faces=[geometry(*p) for p in [(21,9,10,2),(32,14,15,3),(47,21,20,4)]])))
