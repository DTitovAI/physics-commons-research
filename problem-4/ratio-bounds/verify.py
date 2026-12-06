"""Finite checks of supporting lemmas. Run with python3 -I verify.py. No benchmark files."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
import json
from fractions import Fraction

def rank(rows):
    piv={}
    for r in rows:
        while r:
            i=r.bit_length()
            if i not in piv:
                piv[i]=r
                break
            r^=piv[i]
    return len(piv)

def norm_letters():
    # One qubit orbit in the entire allowed box. Split the word by orbit.
    # For the norm only the axis equalities, positions and the folded support matter.
    sites=list(product(range(3), repeat=3))
    code={v:i for i,v in enumerate(product(range(-2,3),repeat=3))}
    def displacement(x,y):
        a=tuple(q-p for p,q in zip(x,y))
        return 1<<code[max(a,tuple(-q for q in a))]
    target=1<<code[(0,0,1)]
    count=Counter()
    sig={}
    for n in range(1,5):
        s=Counter()
        patterns=[p for p in product((1,2,3),repeat=n)
                  if all(x<=1+max(p[:i],default=0) for i,x in enumerate(p))]
        for group in combinations(sites,n):
            if any(min(a)>0 for a in zip(*group)):continue
            ds={(i,j):displacement(group[i],group[j]) for i,j in combinations(range(n),2)}
            for p in patterns:
                fold=0
                for x in p:fold^=x
                norm=0
                for (i,j),v in ds.items():
                    if p[i]!=p[j]:norm^=v
                count[n]+=1
                s[(bool(fold),norm)]+=1
        sig[n]=s
    ok=Counter()
    for k in range(1,5):
        for parts in combinations_with_replacement(range(1,5),k):
            if sum(parts)>4: continue
            for data in product(*(sig[n] for n in parts)):
                norm=0
                for one in data:norm^=one[1]
                if norm!=target:continue
                h=sum(x[0] for x in data)
                assert 1<=h<=3
                if h>=2:assert h==k
                if h==1:
                    central=next(i for i,x in enumerate(data) if x[0])
                    assert parts[central]>=2 and k<=2 and data[central][1]==target
                    if k==2:assert parts[1-central]==2 and data[1-central]==(False,0)
                ok[(parts,h)]+=1
    assert ok and all((3*m)//2+1==m+1+m//2 for m in range(1,65))
    return {'one_orbit_representatives':dict(count),'primitive_norm_signatures':{str(k):v for k,v in ok.items()}}

def cube():
    # Half-edge clique test by exact enumeration on four qubits. Every weight-two
    # eight-clique fits on four qubits by the elementary star/triangle lemma.
    words=[]
    for n in (1,2):
        for s in combinations(range(4),n):
            for axes in product((1,2,3),repeat=n):
                words.append(tuple(sum(((a>>b)&1)<<u for a,u in zip(axes,s)) for b in (0,1)))
    def anti(p,q):return ((p[0]&q[1]).bit_count()+(p[1]&q[0]).bit_count())%2
    adj=[sum(anti(x,y)<<j for j,y in enumerate(words)) for x in words]
    stats=Counter()
    def rec(ix,left):
        if len(ix)+left.bit_count()<8:return
        if len(ix)==8:
            assert all((words[i][0]|words[i][1]).bit_count()==2 for i in ix)
            good=0
            for i in ix:
                d=adj[i]
                for j in ix:
                    if i!=j:d&=~adj[j]
                good+=bool(d)
            stats[good]+=1
            return
        while left:
            bit=left&-left
            left^=bit
            i=bit.bit_length()-1
            rec(ix+[i],left&adj[i])
    rec([], (1<<len(words))-1)
    assert set(stats)=={2}
    vals=[(a,b) for a,b in product(range(1,4),repeat=2) if a+b<=4]
    feasible=[seq for seq in product(vals,repeat=4)
              if all(sum(Fraction(2,3**x[j]) for x in seq)<=1 for j in (0,1))]
    assert feasible==[((2,2),)*4]
    assert all(any(a in heavy and b in heavy for a,b in [(0,1),(2,3)])
               for heavy in combinations(range(4),3))
    # In the even subspace use vectors e_i + e_0 with e_0 a mode coordinate.
    # All entries of the deleted-column minor toggle, as G[0,0]=1 and G[0,i]=0.
    faces=[]
    for bits in range(64):
        rows=[1<<i for i in range(4)]
        for k,(i,j) in enumerate(combinations(range(4),2)):
            if bits>>k&1:rows[i]^=1<<j;rows[j]^=1<<i
        r=rank(rows)
        assert (r==1)==(bits==63)
        faces.append((r,rows))
    mask=(1<<39)-1
    base=[mask^(1<<i) for i in range(15)]
    pairs=[[ (r,[mask^(row<<(15+8*d+4*side)) for side in range(2) for row in rows])
              for r,rows in faces ] for d in range(3)]
    ranks=Counter()
    for (a,x),(b,y),(c,z) in product(*pairs):
        r=rank(base+x+y+z)
        assert r>=14+2*(a+b+c)
        if r<=24:assert min(a,b,c)==1
        ranks[r]+=1
    return {'all_four_qubit_cliques_by_light_duals':dict(stats),
            'face_triples':sum(ranks.values()),'rank_counts':dict(sorted(ranks.items()))}

def components():
    # Independent finite-lift tests, allowing arbitrary edge omissions in the cube
    # and arbitrary occupancies of the centre, six face centres and eight corners
    # of a 3x3x3 grid. They are examples, not a cutoff on the theorem.
    counts=Counter()
    def graph(box):
        s=list(product(*map(range,box)))
        e=[(i,j) for i,j in combinations(range(len(s)),2)
           if sum(abs(x-y) for x,y in zip(s[i],s[j]))==1]
        return s,e
    def check(e):
        neigh=defaultdict(set)
        for i,j in e:neigh[i].add(j);neigh[j].add(i)
        unmarked=set(neigh)
        while unmarked:
            todo=[unmarked.pop()]; comp=[]
            while todo:
                i=todo.pop()
                comp.append(i)
                fresh=neigh[i]&unmarked
                unmarked-=fresh
                todo.extend(fresh)
            n=len(comp)
            deg=[len(neigh[i]) for i in comp]
            assert min(deg)>0 and max(deg)<=6
            charge2=sum((0,2,1,1,1,0,0)[d] for d in deg)
            loss=2-(n%2)
            assert charge2>=2*loss
            if charge2==2*loss:assert n==2 or (n==4 and set(deg)=={2})
            # Independent incidence Gram in a spanning tree basis (a star after
            # row reduction to the zero-sum subspace).
            assert rank([((1<<(n-1))-1)^(1<<j) for j in range(n-1)])==n-loss
            counts['components']+=1
            if charge2==2*loss:counts['equality_n'+str(n)]+=1
            if max(deg)>=5:counts['with_high_degree']+=1
        counts['graphs']+=1
    _,e=graph((2,2,2))
    for m in range(1<<len(e)):check([v for j,v in enumerate(e) if m>>j&1])
    s,e=graph((3,3,3))
    moving=[i for i,x in enumerate(s) if x.count(1)!=1]
    assert len(moving)==15
    for m in range(1<<len(moving)):
        gone={i for j,i in enumerate(moving) if m>>j&1}
        check([(i,j) for i,j in e if i not in gone and j not in gone])
    assert counts['with_high_degree']>0
    return dict(counts)

def shapes():
    s=list(combinations_with_replacement(range(1,5),3))
    assert len(s)==20
    return dict(total=len(s),thin=sum(a==1 for a,b,c in s),
                remaining=['x'.join(map(str,q)) for q in s if q[0]>1])

def parity_test():
    # Local part of the SAT search. All directed matchings on 4 data sites,
    # endpoints, Z masks and all four dressings. At most two outside partners
    # can occur for a bond, so four sites cover all affected pairs.
    nodes=range(4)
    matches=[]
    def visit(pool,m):
        if not pool:
            matches.append(m)
            return
        a=min(pool)
        visit(pool-{a},m)
        for b in sorted(pool-{a}):
            visit(pool-{a,b},{**m,a:b})
            visit(pool-{a,b},{**m,b:a})
    visit(set(nodes),{})
    tests=0
    for m in matches:
        parity=[(1<<i) | (1<<m[i] if i in m else 0) for i in nodes]
        for i,j in combinations(nodes,2):
            ends=(1<<i)|(1<<j)
            x=ends ^ sum((1<<a) for a,b in m.items() if ends>>b&1)
            assert sum((((x&p).bit_count()&1)<<a) for a,p in enumerate(parity))==ends
            fixed=ends
            for a,b in m.items():
                if a in (i,j) or b in (i,j):fixed|=(1<<a)|(1<<b)
            for z in range(16):
                w=max((x|(z^u^v)).bit_count() for u in (0,parity[i]) for v in (0,parity[j]))
                assert w==(fixed|z).bit_count()
                tests+=1
    return {'directed_matchings':len(matches),'dressing_tests':tests}

if __name__=='__main__':
    if not __debug__:raise SystemExit("assertions are required")
    print(json.dumps(dict(support=norm_letters(),cube=cube(),finite_lifts=components(),shapes=shapes(),
                          parity=parity_test()),indent=2))
