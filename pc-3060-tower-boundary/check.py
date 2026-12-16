"""Exact rational tests. No external dependencies. Indices start at zero."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict

def rank(columns):
    pivots = {}
    for col in columns:
        a = {k:F(v) for k,v in col.items() if v}
        while a:
            p = min(a)
            c = a[p]
            if p not in pivots:
                pivots[p] = {k:v/c for k,v in a.items()}
                break
            for k,v in pivots[p].items():
                val = a.get(k,0) - c*v
                if val:
                    a[k] = val
                elif k in a:
                    del a[k]
    return len(pivots)

# Physical labels plus, zero, minus. Virtual similarity chosen for integers.
def site(s,sign):
    return ({(0,0,1):2,(1,1,0):-sign},
            {(0,0,0):-1,(0,1,1):1},{(0,1,0):-1})[s]

def mul(A,B):
    out = defaultdict(int)
    for key,a in A.items():
        for u,b in B.items():
            if key[-1] == u[-2]:
                out[tuple(i+j for i,j in zip(key[:-2],u[:-2]))+(key[-2],u[-1])] += a*b
    return {k:v for k,v in out.items() if v}

def add(*args):
    out = defaultdict(int)
    for a,D in args:
        for k,v in D.items():
            out[k] += a*v
    return {k:v for k,v in out.items() if v}

def kron(A,B):
    return {(p,q,2*a+c,2*b+d):v*w for (p,a,b),v in A.items()
            for (q,c,d),w in B.items()}

def basis(A):
    out = []
    for a in A:
        if rank(out+[a])>len(out):
            out.append(a)
    return out

cell = list(product(range(3),repeat=2))
letters = [mul(site(a,1),site(b,-1)) for a,b in cell]
T = add(*[(1,kron(a,a)) for a in letters])
assert add((1,letters[3]),(-1,letters[1]))
# The similarity conjugates the even transfer block by diag(2,1).
assert T == {(0,0,0,0):5,(1,1,0,0):4,(0,0,3,3):5,(1,1,3,3):4,
             (0,0,0,3):8,(0,0,3,0):2,(1,1,3,0):2,
             (0,0,1,1):1,(1,1,1,1):-4,(0,0,2,2):1,(1,1,2,2):-4}
print("cell and mixed transfer from raw spin matrices: exact")

# Direct commutator rank on an iteratively generated basis, without
# inserting the even/odd centralizer or its predicted dimensions.
space = [{(0,0,0):1,(0,1,1):1}]
for j in range(1,6):
    space = basis([mul(a,b) for a in space for b in letters])
    assert len(space)==4*j+2
    def columns():
        for x in space:
            for y in space:
                z = kron(x,y)
                yield add((1,mul(z,T)),(-1,mul(T,z)))
    dim = len(space)**2-rank(columns())
    assert dim-1 == 6*j*j+4*j
    print("cells",j+1,"row rank",len(space),"commuting dimension",dim,
          "after scalar",dim-1)

# At j=1 use arbitrary physical primitive entries and directly test
# Y=XA-AX. Keep degree 0 and 1. No centralizer formula is used here.
def defects(X,imag):
    gram = defaultdict(int)
    rows = {}
    for a,b in product(range(9),repeat=2):
        Y = add((1,mul(X[a],letters[b])),(-1,mul(letters[a],X[b])))
        if not Y:
            continue
        rows[a,b,0] = Y.get((2,0,1),0)
        rows[a,b,1] = Y.get((2,0,0),0)-Y.get((2,1,1),0)
        A = mul(letters[a],letters[b])
        for k,v in add((1,kron(A,Y)),(1 if imag else -1,kron(Y,A))).items():
            gram[k]+=v
    rows.update(gram)
    return rows

def variables():
    for w in range(9):
        for p,a,b in product(range(2),repeat=3):
            X = [{} for _ in cell]
            X[w] = {(p,a,b):1}
            yield X

def test(X,imag,row=False,both=False):
    out = defects(X,imag)
    if row or both:
        for w,x in enumerate(X):
            out[w,0]=x.get((1,0,1),0)
            out[w,1]=x.get((1,0,0),0)+x.get((1,1,1),0)
    if both:
        for w,x in enumerate(X):
            for k,v in add((1,kron(letters[w],x)),(1 if imag else -1,kron(x,letters[w]))).items():
                out[k+(0,)]=out.get(k+(0,),0)+v
    return out

totals = [0,0]
for im in [False,True]:
    a,b,c = [rank(test(X,im,row,herm) for X in variables())
             for row,herm in [(False,False),(True,False),(True,True)]]
    print("imaginary" if im else "real", "constraint ranks",a,b,c)
    totals[0]+=b-a
    totals[1]+=c-b
assert totals==[1,11]  # includes the imaginary scalar in the latter
print("two cells: additional obstruction",totals[0],"row obstructions",totals[1]-1)
extra=[{} for _ in cell]
extra[0]={(1,0,0):2,(1,1,1):2}
assert not any(defects(extra,False).values())
assert any(defects(extra,True).values())
assert any(test(extra,False,True).values())
print("exceptional real primitive passes, imaginary and row controls fail")

# A microscopic test: sum the AKLT bond projectors per cell (two
# consecutive bonds), minus the magnetization of that cell.
# All coefficients are multiplied by 6. Couple spin 1 and spin 1 to 2.
def projector(out,inp):
    if sum(out)!=sum(inp):
        return 0
    m=sum(out)
    if m in (0,4):
        return 6
    if m in (1,3):
        return 3
    return (2 if out==(1,1) else 1)*(2 if inp==(1,1) else 1)

def target():
    ans={}
    for a,b in product(range(9),repeat=2):
        w=cell[a]+cell[b]
        terms=[(-6*(2-sum(cell[a])),mul(letters[a],letters[b]))]
        for i in (0,1):
            for xy in cell:
                v=w[:i]+xy+w[i+2:]
                terms.append((projector(w[i:i+2],xy),mul(letters[cell.index(v[:2])],letters[cell.index(v[2:])])))
        for k,t in add(*terms).items():
            ans[(a,b)+k]=t
    return ans

def image(X,restrict):
    out={}
    for a,b in product(range(9),repeat=2):
        for k,t in add((1,mul(X[a],letters[b])),(-1,mul(letters[a],X[b]))).items():
            out[(a,b)+k]=t
    if restrict:
        for w,x in enumerate(X):
            out[w,0]=x.get((1,0,1),0)
            out[w,1]=x.get((1,0,0),0)+x.get((1,1,1),0)
    return out

for restrict in [False,True]:
    cols=[image(X,restrict) for X in variables()]
    ranks = rank(cols),rank(cols+[target()])
    assert ranks == (71,71)
    print("local equation, require physical primitive",restrict,":",*ranks)

# A physical one-spin translation constraint, including the variable flip.
def single(sign):
    return add(*[(1,kron(site(s,sign),site(s,sign))) for s in range(3)])

def flip(F):
    return {k:(-1)**(k[0]+k[1])*t for k,t in F.items()}

assert T==mul(single(1),single(-1))
def microscopic(space,sign):
    def columns():
        for x in space:
            for y in space:
                z=kron(x,y)
                yield add((1,mul(z,single(sign))),(-1,mul(single(1),flip(z))))
    return len(space)**2-rank(columns())-1

ws=[{(0,0,0):1,(0,1,1):1}]
for i in range(1,11):
    ws=basis([mul(b,site(s,(-1)**(i-1))) for b in ws for s in range(3)])
    q=microscopic(ws,(-1)**i)
    print("spin range",i+1,"physical rows",len(ws),"ordinary-row defect modulo scalar",q)
    k=(i+1)//2
    if i%2==0:
        assert q==3*k*k+k
    elif i>1:
        assert q==3*k*k-2*k+k%2
    else:
        # Include one extra scalar row, disallow both extra factors.
        Id={(0,0,0):1,(0,1,1):1}
        def lifted():
            for a,x in enumerate(ws+[Id]):
                for b,y in enumerate(ws+[Id]):
                    if a==3 and b==3:
                        continue
                    z=kron(x,y)
                    yield add((1,mul(z,single(-1))),(-1,mul(single(1),flip(z))))
        dim=15-rank(lifted())-1
        assert q==0 and dim==1
        print("range two with extra scalar on at most one leg:",dim)
