"""Local Gram test with exact rational arithmetic. Terms are (start, length, matrix)."""

from collections import defaultdict
from itertools import product
import sympy as s


def word_basis(d, k):
    return list(product(range(d),repeat=k))


def local_generators(d, k, selection):
    words = word_basis(d,k)
    groups = defaultdict(list)
    for j,w in enumerate(words):
        groups[tuple(w.count(a) for a in range(d))].append(j)
    bras=[]
    for q,indices in groups.items():
        allowed=any(all(a<=b for a,b in zip(q,m)) for m in selection)
        for j in (indices[1:] if allowed else indices):
            bra=s.zeros(1,len(words))
            bra[j]=1
            if allowed:
                bra[indices[0]]=-1
            bras.append(bra)
    basis=s.eye(len(words))
    return [basis[:,j]*bra for j in range(len(words)) for bra in bras]


def normalized_reduction(a, d, sites, retain):
    """Reduced operator on ordered common sites, normalized over sites traced out."""
    keep=[sites.index(i) for i in retain]
    drop=[j for j in range(len(sites)) if j not in keep]
    words=word_basis(d,len(sites))
    rem=word_basis(d,len(keep))
    rem_index={w:i for i,w in enumerate(rem)}
    def reduced_index(w):
        return rem_index[tuple(w[j] for j in keep)]
    result=s.zeros(len(rem))
    for (i,j),x in a.todok().items():
        u,v=words[i],words[j]
        if all(u[h]==v[h] for h in drop):
            result[reduced_index(u),reduced_index(v)]+=x
    return result/d**len(drop)


def solve_factors(n, d, selection, k, remainder):
    """Return the exact squared residual and local factors when it vanishes."""
    if d < 1 or not 1<=k<=n or any(len(m)!=d or sum(m)!=n or min(m)<0 for m in selection):
        raise ValueError("invalid size, range or occupations")
    densities=local_generators(d,k,selection)
    def sites(j,size):
        return tuple((j+a)%n for a in range(size))
    basis=[(sites(j,k),s.ImmutableMatrix(b)) for j in range(n) for b in densities]
    terms=[]
    for j, size, density in remainder:
        a=s.ImmutableMatrix(density)
        if not 1<=size<=n or a.shape != (d**size, d**size):
            raise ValueError("term has inconsistent support or matrix dimensions")
        terms.append((sites(j,size),a))
    reductions={}
    def reduced(a,ss,common):
        key=(a,tuple(ss.index(i) for i in common))
        if key not in reductions:
            reductions[key]=normalized_reduction(a,d,ss,common)
        return reductions[key]
    def inner(left,right):
        ss,a=left
        tt,b=right
        common=tuple(sorted(set(ss)&set(tt)))
        aa,bb=reduced(a,ss,common),reduced(b,tt,common)
        return sum(s.conjugate(x)*y for x,y in zip(aa,bb))/d**len(common)
    h=sum(inner(a,b) for a in terms for b in terms)
    if not basis:
        return h,[]
    gram=s.Matrix(len(basis),len(basis),lambda i,j:inner(basis[i],basis[j]))
    g=s.Matrix([sum(inner(a,b) for b in terms) for a in basis])
    coefficients,parameters=gram.gauss_jordan_solve(g)
    coefficients=coefficients.subs(dict.fromkeys(parameters,0))
    residual=(h-(g.H*coefficients)[0]).simplify()
    factors=[]
    if residual==0:
        for j in range(n):
            atom=sum((coefficients[j*len(densities)+i]*b for i,b in enumerate(densities)),
                     s.zeros(d**k))
            if atom!=s.zeros(d**k):
                factors.append((j,k,atom))
    return residual,factors
