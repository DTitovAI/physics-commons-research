"""PC-11816. Exact test of the two necessary alternatives at p=17.
Standard Python 3.9+. All field indices except -1 are multiplicative exponents.
"""
from itertools import combinations
from math import comb

assert __debug__, "run with assertions"
p, ell = 17, 13
N = ell**4 - 1
S = tuple(range(p))
W = N // p
ZERO = -1
# Quotient by t^4 - 2. Verify t+4 generates every nonzero element.
def make_field():
    u = (1, 0, 0, 0)
    logs = {}
    for i in range(N):
        assert u not in logs and any(u)
        logs[u] = i
        a, b, c, d = u
        u = ((4*a+2*d)%ell, (a+4*b)%ell, (b+4*c)%ell, (c+4*d)%ell)
    assert u == (1, 0, 0, 0) and len(logs) == N and N % p == 0
    assert logs[(ell-1, 0, 0, 0)] == N//2
    # log(1+g^i)
    return [logs.get(((a+1)%ell,b,c,d),ZERO) for a,b,c,d in logs]
PLUS = make_field()

def add(a,b):
    if a == ZERO: return b
    if b == ZERO: return a
    d = PLUS[(a-b)%N]
    return (d+b)%N if d != ZERO else ZERO

def root(k):
    return (k%p)*W

def ft(v, sign):
    ans = []
    for i in S:
        z = ZERO
        for x,a in enumerate(v):
            if a != ZERO:
                z = add(z, (a+sign*i*x*W)%N)
        ans.append(z)
    return ans

def support(v):
    return tuple(j for j in S if v[j] != ZERO)

def padded(cols, values):
    v = [ZERO]*p
    for j, a in zip(cols, values):
        v[j] = a
    return v

def null_vector(rows, cols):
    """Direct RREF of the specified Fourier submatrix. Require nullity <=1."""
    a = [[root(i*j) for j in cols] for i in rows]
    piv = []
    for j in range(len(cols)):
        u = len(piv)
        h = next((k for k in range(u,len(a)) if a[k][j] != ZERO),None)
        if h is None: continue
        a[h],a[u] = a[u],a[h]
        q = a[u][j]
        a[u] = [(z-q)%N if z != ZERO else ZERO for z in a[u]]
        for k,b in enumerate(a):
            if k != u and b[j] != ZERO:
                t = b[j]+N//2
                a[k] = [add(x,(t+y)%N) if y != ZERO else x for x,y in zip(b,a[u])]
        piv.append(j)
    if len(piv) == len(cols): return None
    j, = set(range(len(cols))) - set(piv)
    x = [ZERO]*len(cols)
    x[j] = 0
    for i,k in enumerate(piv):
        if a[i][j] != ZERO:
            x[k] = (a[i][j]+N//2)%N
    ans = padded(cols,x)
    y = ft(ans,1)
    assert all(y[i]==ZERO for i in rows)
    return ans

def reps(k,affine):
    seen = set()
    out = []
    for t in combinations(S,k):
        if t in seen: continue
        out.append(t)
        for a in (range(1,p) if affine else [1]):
            for b in S:
                seen.add(tuple(sorted((a*x+b)%p for x in t)))
    assert len(seen)==comb(p,k)
    return out

def vandermonde(cols):
    """Change the column basis. Row i is X^i modulo prod(X-w^j) over j in cols."""
    q = [0]
    for j in cols:
        v = [ZERO]+q
        for a,b in enumerate(q):
            if b != ZERO:
                v[a] = add(v[a],(b+root(j)+N//2)%N)
        q = v
    k = len(cols)
    assert q[-1]==0
    neg = [(z+N//2)%N if z!=ZERO else ZERO for z in q[:-1]]
    a = [[0 if i==j else ZERO for j in range(k)] for i in range(k)]
    for i in range(k,p):
        b = a[-1]
        z = b[-1]
        v = [ZERO]+b[:-1]
        if z!=ZERO:
            v = [add(x,(z+y)%N) if y!=ZERO else x for x,y in zip(v,neg)]
        a.append(v)
    # Check the original evaluations for every row, including those not selected.
    for i,v in enumerate(a):
        for j in cols:
            t = ZERO
            for d,z in enumerate(v):
                if z != ZERO: t = add(t,(z+root(d*j))%N)
            assert t == root(i*j)
    return a

def deficient(a,rows,k):
    # Remove all coordinate pivot rows and the corresponding columns.
    cols = [j for j in range(k) if j not in rows]
    b = [[a[i][j] for j in cols] for i in rows if i>=k]
    m = len(cols)
    assert len(b)==m+1
    for i in range(m):
        h = i
        while h<=m and b[h][i]==ZERO: h+=1
        if h>m: return True
        b[i],b[h] = b[h],b[i]
        r = b[i]
        for j in range(i+1,m+1):
            v = b[j]
            if v[i]==ZERO: continue
            t = v[i]-r[i]+N//2
            for l in range(i+1,m):
                if r[l]!=ZERO: v[l]=add(v[l],(t+r[l])%N)
    return False

def weighted(v,o,sign):
    assert v[o]==ZERO
    y = ft([(a+(0 if pow(j-o,8,p)==1 else N//2))%N if a!=ZERO else ZERO
            for j,a in enumerate(v)],sign)
    return [(z-root(sign*i*o))%N if z!=ZERO else ZERO for i,z in enumerate(y)]

def inspect(cols,rows):
    f = null_vector(rows,cols)
    assert f is not None
    if support(f)!=cols: return (0,0,0,0)
    H = ft(f,1)
    zeros = [i for i in S if H[i]==ZERO]
    origins = fibers = lines = survivors = 0
    for o in S:
        if o in cols: continue
        origins += 1
        L = weighted(f,o,1)
        for val in sorted({L[i] for i in zeros}):
            fibers += 1
            J = [i for i in zeros if L[i]==val]
            u = null_vector(cols+(o,),J)
            if u is None: continue
            lines += 1
            g = ft(u,1)  # inverse of the minus transform up to scale
            assert set(support(g)).isdisjoint(cols+(o,))
            assert support(ft(g,-1))==support(u)
            M = weighted(g,o,-1)
            values = {M[i] for i in support(H)}
            print('remaining line',cols,rows,'origin',o,'frequency fiber',J,
                  'distinct opposite values',len(values))
            if len(values)==1: survivors+=1
    return (origins,fibers,lines,survivors)

def main():
    assert p%ell==4 and ell!=3
    for n in range(p+1):
        if (2*n-p)%ell: continue
        cand = [r for r in range(min(n,p-n)+1) if (p*p-3*p*r)%ell==0]
        print('level size',n,'possible differences',cand)
        assert not cand
    totals = [0]*6
    for k in range(1,p-1):
        C = reps(k,True)
        R = reps(k+1,False)
        bad = 0
        for c in C:
            M = vandermonde(c)
            for r in R:
                if deficient(M,r,k):
                    bad += 1
                    for j,n in enumerate(inspect(c,r)):
                        totals[j+2] += n
        totals[0]+=len(C)*len(R)
        totals[1]+=bad
        print('k, columns, rows, deficient',k,len(C),len(R),bad,flush=True)
    print('blocks, deficient, origins, fibers, lines, survivors',totals)
    assert totals[-1]==0

if __name__=='__main__': main()
