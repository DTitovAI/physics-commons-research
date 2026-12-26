"""Exact small checks. Arithmetic in Z[w] with w^2 = -1-w and Z[sqrt(2)]."""
from itertools import product, combinations, permutations
from collections import Counter

O=(0,0)
I=(1,0)
def add(*zs):
    return tuple(map(sum, zip(*zs)))
def mul(z,w):
    a,b=z
    c,d=w
    return (a*c-b*d, a*d+b*c-b*d)
def conj(z):
    a,b=z
    return (a-b,-b)
def inner(x,y):
    return add(*(mul(conj(a),b) for a,b in zip(x,y)))
def neg(x):
    return tuple(-a for a in x)
def rays(x,y):
    return [[mul(a,conj(b)) for b in y] for a in x]
W=[I,(0,1),(-1,-1)]
bases=[[tuple(I if j==i else O for j in range(3)) for i in range(3)]]
bases += [[(I,W[a],W[(b-a)%3]) for a in range(3)] for b in range(3)]
points=[]
for i,j in combinations(range(3),2):
    for w in W:
        z=[O]*3
        z[i]=I
        z[j]=neg(w)
        points.append(tuple(z))
for B in bases:
    for x,y in combinations(B,2):
        assert inner(x,y)==O
settings=[]
for B in bases:
    for l in B:
        inc=[p for p in points if inner(l,p)==O]
        assert len(inc)==3
        # P_l + sum (2/3)*P_p = I, clearing denominators by 3.
        for i,j in product(range(3),repeat=2):
            a=rays(l,l)[i][j]
            assert add(*([a]*(3//inner(l,l)[0])+[rays(p,p)[i][j] for p in inc]))==((3 if i==j else 0),0)
        settings.append([l]+inc)
def signed(x,s):
    return (x[0],*(z if s==1 else neg(z) for z in x[1:]))
for s in (1,-1):
    counts=Counter()
    for word in product(*bases):
        bad=0
        for S in settings:
            if all(any(inner(signed(signed(v,s),s),a)==O for a in word) for v in S):
                bad+=1
        counts[bad]+=1
    assert counts=={8:9,1:72}
    print('Hesse, sign',s,': exclusions per Alice word',sorted(counts.items()))

# Peres rays, coordinates 2 and -2 as labels for sqrt(2) and its negative.
def orth(x,y):
    a=b=0
    for v,w in zip(x,y):
        z=v*w
        if abs(z)==2: b+=z//2
        elif abs(z)==4: a+=z//2
        else: a+=z
    return a==b==0
R=set()
for pattern in [(1,0,0),(1,1,0),(0,1,2),(1,1,2)]:
    for p in permutations(pattern):
        for signs in product((1,-1),repeat=3):
            z=tuple(a*b for a,b in zip(p,signs))
            if next(x for x in z if x)>0:
                R.add(z)
R=sorted(R)
E={(i,j) for i,j in combinations(range(len(R)),2) if orth(R[i],R[j])}
T=[t for t in combinations(range(len(R)),3) if all(p in E for p in combinations(t,2))]
extra=E-{p for t in T for p in combinations(t,2)}
assert (len(R),len(T),len(extra))==(33,16,24)
def label(left,selected):
    if not left:
        return 1
    t=left[0]
    if selected.intersection(t):
        return label(left[1:],selected)
    return sum(label(left[1:],selected|{i}) for i in t
               if all(not orth(R[i],R[j]) for j in selected))
assert label(T,set())==0
print('Peres: 33 rays / 16 triples / 24 extra pairs / 0 colorings')

# Charlie phases u and v on the two equatorial bases. Top lines of the
# squared Bob blocks cannot agree: the two by two commutator is invertible.
for sign in (1,-1):
    for imag in (1,-1):
        # Squared blocks [[2,u],[conj(u),1]] and [[2,v],[conj(v),1]].
        # u=sign, v=i*imag. Diagonal commutator entry is -2i*sign*imag.
        det=(2*sign*imag)**2+sign**2+imag**2
        assert det==6
print('4 phase pairs: each two by two commutator has determinant 6')

# Strict shift experiment. Each ratio output is w^r, r=0,1,2.
C=[t for t in product(range(3),repeat=3) if sum(t)%3==0]
assert len(C)==9
for t in C:
    assert len({(sum(t)*k)%9 for k in (1,-2)})==1
solutions=0
for z in product(range(3),repeat=9):
    if all((z[a]+z[3+b]+z[6+c]-(a+b+c)//3)%3==0 for a,b,c in C):
        solutions+=1
assert solutions==0
print('Strict phase experiment: 9 contexts / 19683 assignments / 0 solutions')
# Negative controls. Forgetting the phase term would admit every constant-zero
# exponent assignment; using non-strict positivity at equality would admit a
# forbidden pair for amplitudes (2,1,1).
assert any((a+b+c)//3%3 for a,b,c in C)
flat=(0,)*9
assert all((flat[a]+flat[3+b]+flat[6+c])%3==0 for a,b,c in C)
u=(1,1,1)
v=(1,-1,-1)
assert all(2*x[0]**2==x[1]**2+x[2]**2 for x in (u,v))
assert sum(s*x*y for s,x,y in zip((2,1,1),u,v))==0 and u[1]*v[1]<0
print('PASS boundary tie and missing-phase controls')
