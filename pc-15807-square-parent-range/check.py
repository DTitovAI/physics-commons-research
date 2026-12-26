"""Small exact checks. No libraries outside Python's standard library."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict, Counter
if not __debug__:
    raise RuntimeError("enable assertions")

def entries(tiles,s,counter):
    # Physical label, left, right, top, bottom.
    yield ('vac','v','v','v','v')
    words=[]
    for w in product(range(len(tiles)),repeat=s+1):
        if all(tiles[i][1]==tiles[j][0] for i,j in zip(w,w[1:])):
            words.append((w,w[:-1],w[1:],tuple(tiles[i][2] for i in w),
                          tuple(tiles[i][3] for i in w)))
    words.append(('dummy','left','right','top','bottom'))
    for name,l,r,u,d in words:
        if counter:
            for j in range(s):
                yield (name,(l,j),(r,j+1),u,d)
        else:
            yield (name,l,r,u,d)

def contract(entries,L,torus=False):
    # Enumerate all nonzero tensor products with the shared colours summed.
    rows=[()]
    for _ in range(L):
        rows=[r+(t,) for r in rows for t in entries if not r or r[-1][2]==t[1]]
    if torus:rows=[r for r in rows if r[0][1]==r[-1][2]]
    cols=defaultdict(Counter)
    def stack(squares,bot):
        if len(squares)<L:
            for row in rows:
                if squares and tuple(t[3] for t in row)!=bot:continue
                stack(squares+(row,),tuple(t[4] for t in row))
            return
        top=tuple(t[3] for t in squares[0])
        if torus and bot!=top:return
        boundary=() if torus else (tuple((r[0][1],r[-1][2]) for r in squares),top,bot)
        cols[boundary][tuple(t[0] for r in squares for t in r)]+=1
    stack((),())
    return cols

def tiling_checks():
    cases=[[(0,0,0,0)],[(0,1,0,0),(1,0,0,0)],[(i,i,i,i+1) for i in range(3)],[(0,1,0,0)]]
    count=0
    for s in (2,3):
        for i,tiles in enumerate(cases):
            bare=list(entries(tiles,s,False))
            wired=list(entries(tiles,s,True))
            for n in range(1,s+2):
                cols=contract(wired,n)
                assert all(sum(c.values())==1 for c in cols.values())
                got={v for c in cols.values() for v in c}
                expect={('vac',)*(n*n)}
                if n<=s:expect.update(v for c in contract(bare,n).values() for v in c)
                assert got==expect
                if n==1:assert len(got)>1
                if i==0 and n==s+1:
                    assert len({v for c in contract(bare,n).values() for v in c})>len(got)
                count+=len(cols)
            for L in (3,4):
                vac=('vac',)*(L*L)
                assert dict(contract(wired,L,True))=={():Counter({vac:1})}
                per=contract(bare,L,True)[()]
                assert (len(per)>1)==(i==0 or (i==1 and L%2==0))
                if L>s:
                    for v in per:
                        for n in range(2,s+1):
                            allowed={u for c in contract(wired,n).values() for u in c}
                            for a,b in product(range(L),repeat=2):
                                sub=tuple(v[((a+x)%L)*L+(b+y)%L] for x,y in product(range(n),repeat=2))
                                assert sub in allowed
    print("Boundary columns checked:",count,"for s=2,3 and four tile sets.")
    print("Torus tests passed: every counter contraction is the single vacuum with coefficient 1.")
    print("The periodic witnesses without counters satisfy each smaller local counter projector.")

def cover(L,ell,p):
    N=L//ell
    loc=[min(i//ell,N-1) for i in range(L)]
    lengths=Counter(loc)
    multiplicity=Counter()
    for a,b in product(range(L),repeat=2):
        i,j=loc[a],loc[b]
        assert (loc[(a+p-1)%L]-i)%N<=1
        assert (loc[(b+p-1)%L]-j)%N<=1
        assert lengths[i]+lengths[(i+1)%N]<=4*ell-2
        for inc in (0,1):
            multiplicity[(i,(j+inc)%N,0)]+=1
            multiplicity[((i+inc)%N,j,1)]+=1
    assert max(multiplicity.values())<=2*(2*ell-1)**2

for ell in range(1,7):
    for p in range(2,ell+2):
        for L in range(4*ell,7*ell):
            cover(L,ell,p)
print("Two-by-two block cover and incidence counts passed, including torus seams.")
tiling_checks()
delta=F(65,64)**3-1
gamma=(1-18*delta/(1-delta))/2
assert delta==F(12481,262144) and gamma==F(25005,499326)>F(1,20)
print("Perturbative lower bound (reduced):",gamma,"> 1/20.")
# Two rank-one projections onto lines with cosine c, plus a common fixed
# direction. On the 2D complement the maximum sweep singular value is c,
# the sum of forbidden projections has lower eigenvalue 1-c.
for j in range(101):
    c=F(j,100)
    assert (1-c*c)/4<=1-c
    assert c*c*(4+1-c)<=4
    assert (1+c*c-2*c)==(1-c)**2
print("Two-projection sweep bounds passed for 101 angles including degeneracy.")
