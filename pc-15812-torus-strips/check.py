"""Exact finite examples of the strip argument. Python standard library only."""
from itertools import permutations, product
from collections import Counter
from fractions import Fraction as F

assert __debug__

def group_check():
    # Nonabelian regular action plus one trivial summand. The cap is
    # the (1,1) matrix entry in the regular block, not normalized trace.
    G = list(permutations(range(3)))
    ident = tuple(range(3))
    def mul(g,h):
        return tuple(g[i] for i in h)
    def inv(g):
        return tuple(g.index(i) for i in ident)
    def act(g):
        return tuple(G.index(mul(g,h)) for h in G)+(len(G),)
    for g,h in product(G,repeat=2):
        # Entries occupied in the row-first vectorization.
        entries = set(zip(act(g),act(h)))
        assert entries == set(zip(act(mul(g,inv(h))),range(7)))
        assert ((0,0) in entries) == (g==h)
    # Three blocks forming a cycle with an extra parallel bond.
    links = [(0,1),(1,2),(2,0),(1,0)]
    kept = [x for x in product(G,repeat=3)
            if all((0,0) in set(zip(act(x[i]),act(x[j]))) for i,j in links)]
    assert kept == [(g,g,g) for g in G]
    assert F(len(G)**2,len(G)**3)==F(1,len(G))
    print('S3 with an extra trivial summand: 36 bond pairs and 216 assignments checked.')

def rank(rows):
    B = {}
    for x in rows:
        while x:
            k = x.bit_length()
            if k in B:
                x ^= B[k]
            else:
                B[k] = x
                break
    return len(B)

def cross(m,w):
    L = m+w
    C = set(product(range(L),repeat=2))-set(product(range(m),repeat=2))
    V = sorted(C)
    internal = []
    ports = {}
    # A port label is the disk site and its outgoing geometric direction.
    for x,y in product(range(L),repeat=2):
        for dx,dy in ((1,0),(0,1)):
            p,q = (x,y),((x+dx)%L,(y+dy)%L)
            if p in C and q in C:
                internal.append((V.index(p),V.index(q)))
            elif p in C:
                ports[(q,-dx,-dy)] = V.index(p)
            elif q in C:
                ports[(p,dx,dy)] = V.index(q)
    assert len(ports)==4*m
    generators = [(1<<i)^(1<<j) for i,j in internal]
    assert rank(generators)==len(V)-1
    counts = Counter({0:1})
    for g in generators:
        old = list(counts.items())
        for x,a in old:
            counts[x^g] += a
    cap = F(2**(len(V)-1),2**len(internal))
    diag = []
    for b in product((0,1),repeat=4*m):
        rhs = 0
        for tag,bit in zip(sorted(ports),b):
            rhs ^= bit << ports[tag]
        diag.append(cap * counts[rhs])
        assert diag[-1] == (sum(b)%2==0)
    return sorted(ports),diag

def loop_check():
    for m in (1,2,3):
        a = cross(m,1)
        assert a==cross(m,2)
        print('disk',m,'cross widths 1 and 2, supported inverse on',len(a[1]),'boundary words')
    for L in (2,3,4):
        def bond(x,y,k):
            return 1<<(2*((x%L)*L+y%L)+k)
        faces,stars = [],[]
        for x,y in product(range(L),repeat=2):
            stars.append(bond(x,y,0)^bond(x,y,1)^bond(x-1,y,0)^bond(x,y-1,1))
            faces.append(bond(x,y,0)^bond(x,y,1)^bond(x,y+1,0)^bond(x+1,y,1))
        assert 2*L*L-rank(stars)-rank(faces)==2
        assert all(bin(s & f).count('1')%2==0 for s in stars for f in faces)
    print('Four winding sectors on sides 2,3,4.')

def phase_and_support():
    # A product vector with a single-site scalar. An even seed by itself
    # would miss a minus sign. Growth by one in both directions detects it.
    for z in (-1,1,2):
        for L in range(1,8):
            assert z**(L**2)*z**(2*L+1)==z**((L+1)**2)
        # f_j = (1-z^(2L+1))^2, L=2+j. Three-dimensional diagonal transfer.
        u = [1,-2*z**5,z**10]
        T = [1,z*z,z**4]
        vals = [sum(c*r**j for c,r in zip(u,T)) for j in range(12)]
        assert vals == [(1-z**(5+2*j))**2 for j in range(12)]
        assert (not any(vals[:3]))==(z==1)
        if z==-1:
            assert z**4==1 and vals[0]==4
    # D=[1,i]. The contraction uses D^T. Its conjugate would fail this test.
    assert 1+1j*1j==0 and 1+1j*(-1j)==2
    # Rank-one support. A difference can vanish only on accessible inputs.
    Q = ((1,0),(0,0))
    R = ((0,1),(0,0))
    assert not any(sum(R[i][k]*Q[k][j] for k in range(2))
                   for i,j in product(range(2),repeat=2))
    print('Phase, normalization, restricted support and transpose controls passed.')

def dressing():
    # Simulate two successive translation-invariant layers of invertible
    # shears on separate slots per site. The inserted row and column start zero.
    def V(b,L,inverse):
        shifts = [(1,0),(0,1)]
        if inverse:
            shifts.reverse()
        t = -1 if inverse else 1
        for dx,dy in shifts:
            for x,y in product(range(L),repeat=2):
                p = (x,y,dy)
                q = ((x+dx)%L,(y+dy)%L,dx)
                b[q] += 2*t*b[p]
    for L in (6,7,8):
        for bit in product(range(L),range(L),range(2)):
            b = {k:int(k==bit) for k in product(range(L),range(L),range(2))}
            V(b,L,True)
            c = {k:b.get(k,0) for k in product(range(L+1),range(L+1),range(2))}
            V(c,L+1,False)
            assert all(c[x,y,s]==int((x,y,s)==bit)
                       for x,y,s in product(range(2,L-2),range(2,L-2),range(2)))
    print('Two invertible shear layers cancel on the interior on sides 6,7,8.')

group_check()
loop_check()
phase_and_support()
dressing()
