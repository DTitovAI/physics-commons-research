"""Exact tests of the two-setting construction, including simultaneous merging."""
from itertools import product, combinations
from fractions import Fraction as F
from collections import defaultdict

def select(columns):
    # Forward elimination on columns, with independent column indices.
    pivots = {}
    for index, col in enumerate(columns):
        a = list(map(F, col))
        for j, p in sorted(pivots.items()):
            if a[j]:
                a = [u - a[j]*v for u,v in zip(a,p)]
        j = next((i for i,x in enumerate(a) if x), None)
        if j is not None:
            pivots[j] = [x/a[j] for x in a]
            yield index
        if len(pivots) == len(a):
            break

def rank(rows):
    return len(list(select(rows)))

def inverse(cols):
    d = len(cols)
    a = [list(map(F,row)) + [F(i==k) for k in range(d)]
         for i,row in enumerate(zip(*cols))]
    for j in range(d):
        k = next(k for k in range(j,d) if a[k][j])
        a[j],a[k] = a[k],a[j]
        a[j] = [u/a[j][j] for u in a[j]]
        for i in range(d):
            if i != j and a[i][j]:
                a[i] = [u-a[i][j]*v for u,v in zip(a[i],a[j])]
    z = [row[d:] for row in a]
    for i,row in enumerate(z):
        for j,col in enumerate(cols):
            assert sum(x for x,b in zip(row,col) if b) == (i==j)
    return z

def square():
    # Coordinates on the square are bit 1 and the complement of bit 2.
    # First setting + chooses x_1, second setting + chooses -1.
    for x,y,u,w in product((0,1), repeat=4):
        h=x if u==0 else 1-y
        k=-1 if w==0 else -x-(1-y)
        a,b,m,n=[1-2*i for i in (x,y,u,w)]
        assert -4*(h+k)==2+a*m+b*m+a*n-b*n
    # 1 < sqrt(2) < 3/2. The gain is (sqrt(2)-1)/2.
    assert 1 < 2 < F(9,4)

def cube(t):
    words=list(product(range(2),repeat=t))
    u=tuple(range(t))
    pairs=list(combinations(u,2))
    alphabets=[tuple(i for i in u if i!=j) for _,j in pairs]+[(0,1)]
    d=(t+1)*(2+len(pairs)*(t-2))
    raw=[]; tight=[]; expanded=[]; labels=[]
    lowest=F(1)
    for x in words:
        s=(1,)+x
        a=tuple(i for i in u if x[i]==max(x))
        b=tuple(i for i,v in enumerate((-1,-sum(x))) if v==-max(x))
        assert a and b
        for i,j in product(u,(0,1)):
            value=x[i]+(-1 if j==0 else -sum(x))
            assert value<=0 and (value==0)==(i in a and j in b)
            if value==0:
                tight.append((x,(i,j)))
                raw.append(s+tuple(z*int(i==k) for k in u[1:] for z in s)
                           +tuple(z*j for z in s))
        lowest=min(lowest,F(1,len(words)*len(a)),F(1,len(words)*len(b)))
        maps=[tuple(i if k==j else k for k in a) for i,j in pairs]+[b]
        # Uniform word and conditionally uniform unmerged choices.
        for m in maps:
            for i in set(m):
                lowest=min(lowest,F(m.count(i),len(words)*len(m)))
        base=tuple(m[0] for m in maps)
        choices=[base]+[base[:y]+(i,)+base[y+1:] for y,m in enumerate(maps)
                        for i in sorted(set(m)) if i!=base[y]]
        for z in choices:
            col=s+tuple(h*int(c==k) for c,alphabet in zip(z,alphabets)
                        for k in alphabet[1:] for h in s)
            assert len(col)==d and set(col)<={0,1}
            labels.append((x,z))
            expanded.append(col)
    assert lowest >= F(1,len(words)*t)
    original=rank(raw)
    assert original==(t+1)*(t+1)-1
    merged=radius(expanded,labels,lowest)
    drops=[]
    # Raw columns are consecutive blocks (1,x), one for the marginal,
    # then t-1 for the first setting and one for the second.
    for h in range(t):
        projected=[tuple(v for j,v in enumerate(col) if j%(t+1)!=h+1)
                   for col in raw]
        assert len(projected[0])==t*(t+1)
        # Keep the complete word as a hidden variable.
        drops.append(radius(projected,tight,lowest))
    print('t',t,'tight rank',original,'mergers',len(pairs),'expanded rank',d,
          'min mass',lowest,'merge radius',merged,'min deletion radius',min(drops),
          'quantum weight',min([merged]+drops)/2)

def radius(expanded,labels,lowest):
    d=len(expanded[0])
    ids=list(select(expanded))
    assert len(ids)==d
    inv=inverse([expanded[i] for i in ids])
    group=defaultdict(lambda:[F(0)]*(d-1))
    for i,row in zip(ids,inv):
        x,z=labels[i]
        for y,c in enumerate(z):
            key=x,y,c
            group[key]=[a+b for a,b in zip(group[key],row[1:])]
    bound=max(sum(map(abs,row)) for row in group.values())
    return lowest/bound

def layers():
    # Exhaust all row bases on two bits and one three-valued input.
    words=list(product(range(2),range(2),range(3)))
    rows=[(1,i,j,int(k==1),int(k==2)) for i,j,k in words]
    r=len(rows[0])
    bases=[]
    for ids in combinations(range(len(rows)),r):
        cols=[rows[i] for i in ids]
        if rank(cols)<r:
            continue
        inv=inverse(cols)
        # vec is the expansion of a row in the basis.
        reps=[[sum(a for a,b in zip(row,x) if b) for row in inv] for x in rows]
        bases.append((ids,reps))
    for lifted in [False,True]:
        h=[i if lifted and k else max(i,j) for i,j,k in words]
        zeros=[]; cells=set()
        for ids,reps in bases:
            res=[v-sum(c*h[j] for c,j in zip(rep,ids)) for v,rep in zip(h,reps)]
            if min(res)<0:
                continue
            cell=tuple(i for i,g in enumerate(res) if not g)
            if cell in cells:
                continue
            cells.add(cell)
            for i in cell:
                if i not in ids:
                    eq=[F(0)]*len(rows)
                    eq[i]=1
                    for c,j in zip(reps[i],ids):
                        eq[j]-=c
                    zeros.append(eq)
        active=[]
        for j in range(3):
            diffs=[{h[a]-h[b] for a,x in enumerate(words) for b,y in enumerate(words)
                    if x[j]==lev and y[j]==0 and x[:j]+x[j+1:]==y[:j]+y[j+1:]}
                   for lev in range(1,3)]
            active.append(any(len(z)>1 for z in diffs))
        assert active==[True,True,lifted]
        assert rank(zeros)==len(rows)-r-1
        assert len(cells)>=2
        print('2x2x3 bases',len(bases),'cells',len(cells),'residual rank',
              rank(zeros),'active',sum(active))

if __name__=='__main__':
    assert __debug__
    square()
    layers()
    for t in (2,3,4,5):
        cube(t)
