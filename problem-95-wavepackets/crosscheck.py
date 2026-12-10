"""Compare an internal-label Fock expansion with the permutation Gram formula."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from math import factorial, prod

perms = tuple(permutations(range(3)))
patterns = tuple(combinations_with_replacement(range(6),3))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def orbit_gram(tags):
    return [[prod(dot(tags[p[j]],tags[q[j]]) for j in range(3)) for q in perms] for p in perms]

def rank(matrix):
    a = [[F(x) for x in row] for row in matrix]
    pivotrow=0
    for j in range(len(a[0])):
        i=next((i for i in range(pivotrow,len(a)) if a[i][j]),None)
        if i is None:continue
        a[i],a[pivotrow]=a[pivotrow],a[i]
        for k in range(pivotrow+1,len(a)):
            c=a[k][j]/a[pivotrow][j]
            a[k]=[u-c*v for u,v in zip(a[k],a[pivotrow])]
        pivotrow+=1
    return pivotrow

def fock(U,norm_sq,tags,x,sgn):
    raw=Counter()
    for bits,s in [(x,1),(tuple(1-k for k in x),sgn)]:
        state={():s}
        for i,k in enumerate(bits):
            routes=[((m,c),U[m][2*i+k]*v) for m in range(6) for c,v in enumerate(tags[i])
                    if v and U[m][2*i+k]]
            after=Counter()
            for occ,u in state.items():
                for label,v in routes:
                    after[tuple(sorted((*occ,label)))]+=u*v
            state=after
        raw.update(state)
    law=Counter()
    norm=2*norm_sq**3*prod(dot(v,v) for v in tags)
    for occ,a in raw.items():
        factor=prod(factorial(k) for k in Counter(occ).values())
        law[tuple(m for m,_ in occ)]+=F(a*a*factor,norm)
    return law

def gram_probability(U,norm_sq,tags,G,x,sgn,occ):
    def coeff(p):
        w=prod(U[m][2*k+x[k]] for m,k in zip(occ,p))
        z=prod(U[m][2*k+1-x[k]] for m,k in zip(occ,p))
        return w+sgn*z
    v=[coeff(p) for p in perms]
    denom=2*norm_sq**3*prod(dot(t,t) for t in tags)*prod(factorial(k) for k in Counter(occ).values())
    return F(sum(v[i]*dot(row,v) for i,row in enumerate(G)),denom)

def crosscheck():
    w=(1,2,-1,1,2,3)
    d=dot(w,w)
    U=[[d*int(i==j)-2*w[i]*w[j] for j in range(6)] for i in range(6)]
    assert all(dot(U[i],U[j])==d*d*int(i==j) for i in range(6) for j in range(6))
    unit=(1,0,0)
    cases=[((unit,unit,unit),1),((unit,unit,(3,1,0)),3),
           ((unit,(1,1,0),(2,-1,0)),5),((unit,(1,1,0),(1,1,1)),6)]
    checked=0
    for tags,r in cases:
        G=orbit_gram(tags); assert rank(G)==r
        per_pattern={pat:[] for pat in patterns}
        for b,c,sgn in product((0,1),(0,1),(-1,1)):
            x=(0,b,c)
            direct=fock(U,d*d,tags,x,sgn)
            assert sum(direct.values())==1
            for occ in patterns:
                p=gram_probability(U,d*d,tags,G,x,sgn,occ)
                assert p==direct[occ]
                per_pattern[occ].append(p);checked+=1
        for occ,values in per_pattern.items():
            total=sum(values)
            if not total:continue
            f=max(values)/total
            if r>1: assert f<1
            if r==3: assert f<=F(28,29)
            if r==1 and len(set(occ))<3: assert f<=(F(1,2) if len(set(occ))==1 else F(3,4))
    return {"network":"dense rational six-mode Householder",
            "input_laws":32, "output_occupations_per_input":len(patterns),
            "exact_probability_comparisons":checked, "permutation_gram_ranks":[r for _,r in cases]}
