"""Cross-check the geometry against physical spin bonds and the single-source bound."""
from itertools import permutations, product
from functools import lru_cache
from pathlib import Path
import json

import sympy as sp

from verify import DEN, graph_types, sector_basis, sector_operators, verify_graph


@lru_cache(None)
def labelled_type(size, edges):
    # An independent encoding by a bit string followed by canonical relabelling.
    def bits(order):
        return sum(1 << (size*order[a]+order[b]) for a, b in edges)
    best = min(permutations(range(size)), key=bits)
    return tuple(sorted((best[a], best[b]) for a, b in edges))


def physical(lx, ly, z):
    steps = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    def move(v, delta):
        return ((v[0]+delta[0]) % lx, (v[1]+delta[1]) % ly)
    pairs = {}
    for x, y in product(range(lx), range(ly)):
        if (x-y) % 2 == 0:
            offsets = ((1,0), (0,1)) if (x+z) % 2 else ((0,0), (1,1))
            pairs[x,y] = tuple(move((x,y), d) for d in offsets)
    owner = {p: d for d, pair in pairs.items() for p in pair}
    arcs = set()
    tips = set()
    for d,(s,t) in pairs.items():
        joint = {move(s,w) for w in steps} & {move(t,w) for w in steps}
        assert len(joint) == 2 and not joint & tips
        tips.update(joint)
        arcs.update((d,owner[p]) for p in joint)
    assert len(tips) == lx*ly and len(arcs) == lx*ly
    adj = {q: set() for q in pairs}
    for a,b in arcs:
        adj[a].add(b)
        adj[b].add(a)
    # Even horizontal translations reduce roots to one representative per parity of x.
    rooted = {frozenset({p}) for p in ((0,0), (1,1))}
    found = []
    for k in range(1, 7):
        kinds = set()
        for s in rooted:
            sites = sorted(s)
            edges = tuple((i,j) for i,a in enumerate(sites) for j,b in enumerate(sites) if (a,b) in arcs)
            kinds.add(labelled_type(k, edges))
        found.append(kinds)
        if k < 6:
            rooted = {s | {b} for s in rooted for a in s for b in adj[a] - s}
    return found


def spin_check():
    half = sp.Rational(1,2)
    spin = [sp.Matrix([[0,half],[half,0]]), sp.Matrix([[0,-sp.I*half],[sp.I*half,0]]),sp.diag(half,-half)]
    def at(i,a):
        return sp.kronecker_product(*(spin[a] if j == i else sp.eye(2) for j in range(3)))
    T=[at(0,a)+at(1,a) for a in range(3)]
    D=sum((T[a]*T[a] for a in range(3)),sp.zeros(8))/2
    h=sum((T[a]*at(2,a) for a in range(3)),sp.zeros(8))-T[2]/2
    assert D*D==D and h*D==h
    vals=h.eigenvals()
    least=-(1+sp.sqrt(3))/2
    assert least in vals and all(sp.simplify(x-least)>=0 for x in vals)
    return str(least)



def independent_operators():
    """Match exchange matrices to a direct Pauli construction, including noncollinear fields."""
    k=3
    arcs=((0,1),(0,2))
    half=sp.Rational(1,2)
    single=[sp.Matrix([[0,half],[half,0]]),sp.Matrix([[0,sp.I*half],[-sp.I*half,0]]),sp.diag(-half,half)]
    def at(b,a):
        return sp.kronecker_product(*(single[a] if j==b else sp.eye(2) for j in reversed(range(2*k))))
    T=[[at(2*i,a)+at(2*i+1,a) for a in range(3)] for i in range(k)]
    Q=[sum((x*x for x in v),sp.zeros(4**k))/2 for v in T]
    B=[sum((T[i][a]*at(2*j,a) for a in range(3)),sp.zeros(4**k)) for i,j in arcs]
    operators=Q+B+[Q[i]*Q[j] for i,j in arcs]
    for m in range(2*k+1):
        st=sector_basis(k,m)[0].tolist()
        reconstructed,z,vacuum=sector_operators(k,arcs,m)
        for ref,got in zip(operators,reconstructed):
            assert 4*ref.extract(st,st)==sp.Matrix(got.toarray())
        for i in range(k):
            assert T[i][2].extract(st,st)==sp.diag(*map(int,z[i]))
    item=next(it for it in json.loads((Path(__file__).parent/'weights.json').read_text())["graphs"]
              if it["size"]==k and tuple(map(tuple,it["arcs"]))==arcs)
    orientations=((sp.Rational(3,5),sp.Rational(4,5),0),(0,sp.Rational(5,13),sp.Rational(12,13)))
    fields=[sp.Rational(63,100)*sum((x*j for x,j in zip(T[i],v)),sp.zeros(4**k)) for i,v in zip((1,2),orientations)]
    full=sp.Rational(1743,2000)*sum(Q,sp.zeros(4**k))+sp.Rational(63,100)*sum(B,sp.zeros(4**k))-sum(fields,sp.zeros(4**k))
    pieces=sp.zeros(4**k)
    for row,field in zip(item["numerators"],fields):
        pieces+=sum((sp.Rational(n,DEN)*o for n,o in zip(row,operators)),sp.zeros(4**k))-field
    assert full==pieces
    # Preserve the prescribed column total while making one local inequality false.
    bad=dict(item,numerators=[r.copy() for r in item["numerators"]])
    moved=bad["numerators"][0][0]+DEN//2
    bad["numerators"][0][0]-=moved
    bad["numerators"][1][0]+=moved
    try:
        verify_graph(k,arcs,bad)
    except (AssertionError,ArithmeticError):
        return True
    raise ArithmeticError("Incorrect coefficients passed the energy check.")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    ref=graph_types()
    known=[{labelled_type(k,edges) for edges in ref[k]} for k in range(1,7)]
    cases={}
    for x,y in ((6,6),(6,8),(8,6),(8,10)):
        even,odd=(physical(x,y,z) for z in range(2))
        union=[a|b for a,b in zip(even,odd)]
        assert all(found <= allowed for found,allowed in zip(union[:5],known[:5]))
        assert [len(t) for t in union[:5]] == [1,1,3,7,19]
        if min(x,y)>=8:
            assert union[5] == known[5] and len(union[5])==53
        cases[f"{x}x{y}"]={"counts":[len(g) for g in union], "six_types_outside_planar_list":len(union[5]-known[5])}
    print(json.dumps({"physical_tori":cases,"single_source_least_eigenvalue":spin_check(), "direct_spin_reconstruction_and_negative_control":independent_operators()},indent=2))
