"""Finite diagnostics for the entropy coordinates and direct face tests."""
from collections import Counter
from itertools import product
from math import fsum, log2, isclose
from fractions import Fraction as Q


def near(a,b):
    assert isclose(a,b,rel_tol=0,abs_tol=2e-12),(a,b)


def H(a):
    return fsum(-float(t)*log2(float(t)) for t in a if t)


def inspect(law):
    assert sum(law.values())==1 and min(law.values())>=0
    h={}
    for a in range(1,8):
        masses=Counter()
        for triple,w in law.items():
            masses[tuple(x for i,x in enumerate(triple) if (a>>i)&1)]+=w
        h[a]=H(masses.values())
    k=sum(h[i] for i in (3,5,6))-sum(h[i] for i in (1,2,4,7))
    s=[h[7]-h[7-i] for i in (1,2,4)]
    p=[h[i]+h[j]-h[i+j] for i,j in ((1,2),(1,4),(2,4))]
    assert min(s+p+[k+a for a in p])>=-2e-12
    for a in range(1,8):
        near(h[a],k*min(2,bin(a).count('1'))+
             sum(v for i,v in zip((1,2,4,3,5,6),s+p) if a&i))
    return [k]+s+p


def match(law,want):
    got=inspect(law)
    assert len(got)==len(want)
    for a,b in zip(got,want):
        near(a,b)


def compositions(d,n):
    if d==1:
        yield (n,)
        return
    for j in range(n+1):
        for tail in compositions(d-1,n-j):
            yield (j,)+tail


def vertex_values(eq,d):
    # Enumerate all vertices of a simplex cut by homogeneous equations.
    rows=[[Q(a) for a in row]+[Q(0)] for row in eq]
    rows.append([Q(1)]*(d+1))
    for mask in range(1,1<<d):
        indices=[i for i in range(d) if mask>>i&1]
        s=len(indices)
        mat=[[row[i] for i in indices]+[row[-1]] for row in rows]
        for j in range(s):
            i=next((i for i in range(j,len(mat)) if mat[i][j]),None)
            if i is None:
                break
            mat[i],mat[j]=mat[j],mat[i]
            z=mat[j][j]
            mat[j]=[x/z for x in mat[j]]
            for i in range(len(mat)):
                if i!=j:
                    mat[i]=[x-mat[i][j]*y for x,y in zip(mat[i],mat[j])]
        else:
            if any(row[-1] for row in mat[s:]):
                continue
            ans=[Q(0)]*d
            for j,i in enumerate(indices):
                ans[i]=mat[j][-1]
            if all(ans[i]>0 for i in indices):
                yield tuple(ans)


def corners(table):
    # row-law constraints are equal color masses in all columns
    def vertices(rows):
        eq=[[int(row[j]==c)-int(row[0]==c) for row in rows]
            for c in set(sum(rows,())) for j in range(1,len(rows[0]))]
        return list(vertex_values(eq,len(rows)))
    colors=set()
    count=0
    for v,w in product(vertices(table),vertices(tuple(zip(*table)))):
        a=Counter()
        law={}
        for i,j in product(range(len(v)),range(len(w))):
            c=table[i][j]
            a[c]+=v[i]*w[j]
            law[i,j,c]=v[i]*w[j]
        colors.add(tuple(sorted(a.items())))
        k=H(a.values())
        match(law,[k,H(v)-k,H(w)-k,0,0,0,0])
        count+=1
    assert len(colors)<=1
    return count


triples=list(product((0,1),repeat=3))
count=0
for a in compositions(8,8):
    inspect(dict(zip(triples,[Q(x,8) for x in a])))
    count+=1
assert count==6435
print('All',count,'binary laws of denominator 8 pass (2) and nine inequalities.')
checked=0
for seq in product((0,1),repeat=9):
    t=tuple(seq[i:i+3] for i in (0,3,6))
    checked+=corners(t)
print('512 binary colorings of a 3 by 3 rectangle,',checked,'vertex pairs checked.')
T=tuple(tuple((0,0,1,2)[(i+j)%4] for j in range(4)) for i in range(4))
assert corners(T)>0
match({(i,j,T[i][j]):Q(1,16) for i,j in product(range(4),repeat=2)},
      [1.5,.5,.5,0,0,0,0])
print('Four residues grouped into three labels give the (1.5,0.5,0.5) corner.')
for m,n,v in ((1,2,Q(1,8)),(2,3,Q(1,16))):
    law={}
    for i,j in product(range(m),range(n)):
        for g,size,weight,shift in ((0,m,1-v,i),(1,n,v,j)):
            for a in range(size):
                law[(i,j),(g,a),(g,(a+shift)%size)]=weight/(m*n*size)
    k=(1-float(v))*log2(m)+float(v)*log2(n)
    B=H([1-v,v])+k
    L=log2(m*n)
    assert log2(m)<k<=B<log2(n)
    match(law,[k,L-k,0,0,0,0,B-k])
    assert log2(n)<=B*(L-log2(m))/(k-log2(m))
    print('Opposite pair, two classes',m,n,'k,L,B =',*(round(x,9) for x in (k,L,B)))
for n in range(2,9):
    law={(i,(i+j)%n,j):Q(j+1,n*(n*(n+1)//2)) for i,j in product(range(n),repeat=2)}
    k=H([Q(j+1,n*(n+1)//2) for j in range(n)])
    match(law,[k,0,0,0,log2(n)-k,0,0])
print('Incident pair, cyclic construction checked at 7 sizes.')
