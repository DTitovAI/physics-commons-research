"""Exact tests. No input or third-party packages. Run python3 -B check.py."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, combinations
from math import comb, factorial


def integral_spectrum(size, action, limit):
    # action(v) applies L. Expand prod_{i=0}^{k-1}(L-iI)e.
    # For the regular walk, the column at the identity tests every column by translation.
    # In the ordinary case the caller uses a separate computation below.
    v = [1] + [0] * (size - 1)
    binmom = []
    for k in range(limit + 1):
        binmom.append(F(size * v[0], factorial(k)))
        v = [x - k*y for x, y in zip(action(v), v)]
        if not any(v):
            break
    assert not any(v), "example outside integral test scope"
    # tr binomial(L,k) = sum_j b_j binomial(j,k)
    b = {}
    for j in reversed(range(len(binmom))):
        x = binmom[j] - sum(t * comb(i, j) for i, t in b.items())
        assert x.denominator == 1 and x >= 0
        if x:
            b[j] = int(x)
    assert sum(b.values()) == size
    return b


def regular(n, edges):
    words = list(permutations(range(n)))
    ids = {w: i for i, w in enumerate(words)}
    def swap(w, a, b):
        x = list(w)
        x[a], x[b] = x[b], x[a]
        return ids[tuple(x)]
    rows = [[swap(w, a, b) for a, b in edges] for w in words]
    m = len(edges)
    def action(v):
        return [m * x - sum(v[j] for j in row) for x, row in zip(v, rows)]
    return integral_spectrum(len(words), action, 2*m)


def ordinary(n, edges):
    # Full determinant by the permutation formula. Entries are polynomials in X.
    deg = Counter(x for pair in edges for x in pair)
    poly = [0]*(n+1)
    for pi in permutations(range(n)):
        if any(i != j and tuple(sorted((i,j))) not in edges for i,j in enumerate(pi)):
            continue
        inversions = sum(pi[i] > pi[j] for i,j in combinations(range(n), 2))
        c = [(-1)**inversions]
        for i,j in enumerate(pi):
            if i == j:
                c = [u - deg[i]*v for u,v in zip([0]+c, c+[0])]
        for k,x in enumerate(c):
            poly[k] += x
    roots = []
    for r in range(n+1):
        while len(poly)>1 and sum(x*r**j for j,x in enumerate(poly)) == 0:
            t = poly[::-1]
            for j in range(1,len(t)):
                t[j] += t[j-1]*r
            assert t[-1] == 0
            poly = t[:-1][::-1]
            roots.append(r)
    assert poly == [1] and roots[0]==0
    return roots


def product(entries, p):
    poly = Counter({0:1})
    for u in entries:
        prev = dict(poly)
        for k,v in prev.items():
            poly[k+u] = (poly[k+u]-v) % p
    return +poly


def peel(b, p):
    # Divide by 1-X^u via the formal series through the original degree.
    poly = +Counter({e:x%p for e,x in b.items()})
    assert poly[0] == 1
    entries = []
    while max(poly):
        u = min(e for e in poly if e)
        copies = (-poly[u])%p
        entries.extend([u]*copies)
        for _ in range(copies):
            old = max(poly)
            for k in range(u,old+1):
                poly[k] = (poly[k]+poly[k-u])%p
            poly = +poly
            assert max(poly)==old-u
    return entries


def endpoint(reduced, p, n, gap):
    assert p*gap >= n
    ans = []
    edge_sum = 0
    for x in reduced:
        y=x
        while y%p==0 and y//p>=gap:
            y//=p
        assert gap<=y<=n and x%y==0
        if y*p==n:
            edge_sum += x
        else:
            ans.extend([y]*(x//y))
    r=n-1-len(ans)
    if r:
        big, rem=divmod(edge_sum-r*gap,n-gap)
        assert p*gap==n and rem==0 and 0<=big<=r
        ans.extend([n]*big+[gap]*(r-big))
    return sorted(ans)


def floors(b,n,m):
    low = sorted(x for x,r in b.items() if 0<x<n for _ in range(r//(n-1)))
    if sum(n-x for x in low) == n*(n-1)-2*m:
        assert len(low)<=n-1
        return low+[n]*(n-1-len(low))
    return None


def test(n, label, edges, p=None):
    edges = set(edges)
    m = len(edges)
    b = regular(n,edges)
    lam = ordinary(n, edges)[1:]
    assert b[0]==1 and min(x for x in b if x)==min(lam)
    W4 = F(sum(r*(m-x)**4 for x,r in b.items()),factorial(n))
    triangles = sum(set(combinations(s,2))<=edges for s in combinations(range(n),3))
    pred = (W4-m-6*comb(m,2)+sum(x*x for x in lam)-4*m)/12
    assert pred==triangles
    reduced=None
    if p:
        assert product(lam,p)==+Counter({x:y%p for x,y in b.items()})
        reduced=peel(b,p)
        if len(reduced)==n-1:
            assert reduced==lam
        if min(lam)*p>=n:
            assert endpoint(reduced,p,n,min(lam))==lam
        assert (sum(x*x for x in reduced)-sum(x*x for x in lam))%(p*(p-1))==0
    cert=floors(b,n,m)
    if 2*min(lam)>=n+2:
        assert cert==lam
    if cert is not None:
        assert cert==lam
    if label=='boundary':
        assert b[n]>(n-1)*lam.count(n) and cert==lam
    if label=='below':
        assert cert is None
    print(label,'n',n,'ordinary',lam,'folded',reduced,'certificate',cert is not None,'triangles',triangles)
    return b


def multipart(*parts):
    labels = [i for i,size in enumerate(parts) for _ in range(size)]
    return {(a,b) for a,b in combinations(range(len(labels)),2) if labels[a]!=labels[b]}


def branching(n,t,p=None):
    # K_n minus K_t. In each tableau, record the content of every box
    # after step t. Sum of those contents is the swap eigenvalue.
    rows={():Counter({0:1})}
    for size in range(1,n+1):
        new={}
        for shape,counts in rows.items():
            for i,z in enumerate(shape+(0,)):
                if i and shape[i-1]<=z:
                    continue
                target=shape[:i]+(z+1,)+shape[i+1:]
                bucket=new.setdefault(target,Counter())
                delta=z-i if size>t else 0
                for val,c in counts.items():
                    bucket[val+delta]+=c
        rows=new
    m=comb(n,2)-comb(t,2)
    b=Counter()
    for counts in rows.values():
        dim=sum(counts.values())
        for val,c in counts.items():
            b[m-val]+=dim*c
    assert b[0]==1 and sum(b.values())==factorial(n)
    if n<=5:
        assert b==regular(n,multipart(t,*([1]*(n-t))))
    lam=[n-t]*(t-1)+[n]*(n-t)
    if p:
        assert product(lam,p)==+Counter({x:y%p for x,y in b.items()})
        reduced=peel(b,p)
        if n==p:
            found=reduced
        else:
            found=endpoint(reduced,p,n,min(e for e in b if e))
        assert found==lam
    if 2*(n-t)>=n+2:
        assert floors(b,n,m)==lam
    w=F(sum(r*(m-x)**4 for x,r in b.items()),factorial(n))
    value=(w-5*m-6*comb(m,2)+sum(x*x for x in lam))/12
    assert value==comb(n-t,3)+t*comb(n-t,2)
    print('branching K%d minus K%d, triangles'%(n,t),value)


if __name__=='__main__':
    test(2,'edge',multipart(1,1),2)
    test(3,'path3',multipart(2,1),3)
    b=test(3,'triangle',multipart(1,1,1),3)
    h=regular(5,set(combinations(range(3),2)))
    assert h=={e:20*c for e,c in b.items()}
    print('triangle plus two isolates: multiplicity factor',h[0])
    test(4,'star4',multipart(1,3),2)
    test(4,'cycle4',multipart(2,2),2)
    test(5,'star5',multipart(1,4),5)
    test(5,'bipartite5',multipart(2,3),5)
    test(5,'tripartite5',multipart(2,2,1),5)
    test(6,'boundary',multipart(2,2,1,1))
    test(6,'below',multipart(3,3))
    test(7,'prime7',multipart(2,3,2),7)
    test(8,'carry8',multipart(4,4),2)
    for row in [(5,3,5),(11,7,11),(12,5,None),(25,20,5),(27,18,3)]:
        branching(*row)
    assert product([1,1,4],2)==product([2,2,2],2)
    print('formal ambiguity at p=2 verified; all exact checks passed')


def all_five_check():
    """Exact cross-check of regular spectral multiplicity congruences in order five.
    No numerical grouping of close eigenvalues. Polynomials are monic, descending.
    """
    from itertools import permutations, combinations
    from collections import Counter
    from math import comb

    N=5
    labels=tuple(range(N))
    pairs=list(combinations(labels,2))
    perms=list(permutations(labels))
    indices={p:i for i,p in enumerate(perms)}

    def multiply(a,b):
        c=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                c[i+j]+=x*y
        return c

    def characteristic(tr):
        out=[1]
        for k in range(1,len(tr)):
            num=-sum(out[k-i]*tr[i] for i in range(1,k+1))
            c,r=divmod(num,k)
            assert r==0
            out.append(c)
        return out

    def regular(edges):
        def transposed(p,i,j):
            t=list(p)
            t[i],t[j]=t[j],t[i]
            return indices[tuple(t)]
        rows=[[transposed(p,i,j) for i,j in edges] for p in perms]
        x=[1]+[0]*119
        tr=[120]
        for _ in perms:
            x=[len(edges)*x[i]-sum(x[j] for j in row) for i,row in enumerate(rows)]
            tr.append(120*x[0])
        return characteristic(tr),tr

    def additive(B,k):
        words=list(combinations(range(4),k))
        A=[[0]*len(words) for _ in words]
        for j,word in enumerate(words):
            for slot,src in enumerate(word):
                for dst in range(4):
                    target=list(word)
                    target[slot]=dst
                    if len(set(target))!=k:continue
                    sign=(-1)**sum(a>b for a,b in combinations(target,2))
                    A[words.index(tuple(sorted(target)))][j]+=sign*B[dst][src]
        X=A
        tr=[len(A)]
        for _ in words:
            tr.append(sum(X[i][i] for i in range(len(A))))
            X=[[sum(x*y for x,y in zip(row,col)) for col in zip(*A)] for row in X]
        return characteristic(tr),tr

    def assert_power(f):
        # For f = g^5, f'g = 5g'f. Recover g at the origin in reverse polynomial order.
        assert f[0]==1 and (len(f)-1)%5==0
        g=[1]
        for j in range(1,(len(f)-1)//5+1):
            x=sum((6*i-5*j)*f[i]*g[j-i] for i in range(1,j+1))
            v,r=divmod(x,5*j)
            assert not r
            g.append(v)
        h=[1]
        for _ in range(5):h=multiply(h,g)
        assert f==h

    def test(edges):
        L=[[0]*5 for i in labels]
        for i,j in edges:
            L[i][i]+=1
            L[j][j]+=1
            L[i][j]=L[j][i]=-1
        # Quotient by constants with representatives x_4=0.
        B=[[L[i][j]-L[4][j] for j in range(4)] for i in range(4)]
        reg,tr=regular(edges)
        f=reg
        for k in range(5):
            poly,ts=additive(B,k)
            if k==1:
                ordinary=poly
                trace2=ts[2]
            for _ in range(1 if k%2 else 4):
                f=multiply(f,poly)
        # At each root E the exponent in f is b_E + odd(E) + 4*even(E).
        assert_power(f)
        m=len(edges)
        w=sum((-1)**k*comb(4,k)*m**(4-k)*tr[k] for k in range(5))
        tri=sum(all(e in edges for e in combinations(triple,2)) for triple in combinations(labels,3))
        assert w==120*(12*tri+m+6*comb(m,2)-trace2+4*m)
        p=ordinary
        for root in range(1,6):
            while len(p)>1:
                q=[1]
                for a in p[1:]:q.append(a+root*q[-1])
                if q[-1]:break
                p=q[:-1]
        return len(p)>1

    def run():
        seen=set()
        stats=Counter()
        for mask in range(1<<len(pairs)):
            edges=frozenset(e for idx,e in enumerate(pairs) if (mask>>idx)&1)
            if edges in seen:continue
            orbit={frozenset(tuple(sorted((p[i],p[j]))) for i,j in edges) for p in perms}
            seen.update(orbit)
            component={0}
            for _ in range(4):
                for i,j in edges:
                    if i in component or j in component:component.update([i,j])
            if len(component)<5:continue
            irr=test(edges)
            stats['classes']+=1
            stats['labelled']+=len(orbit)
            if irr:
                stats['nonintegral classes']+=1
                stats['nonintegral labelled']+=len(orbit)
        assert len(seen)==1024 and stats['labelled']==728 and stats['classes']==21
        print(dict(stats))
        print('Exact fifth powers and triangle identities passed for every connected class on five vertices.')
    run()


if __name__ == "__main__":
    all_five_check()
