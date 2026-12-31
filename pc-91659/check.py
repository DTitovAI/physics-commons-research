"""Exact identities on finite killed walks and one-dimensional bridges.
The finite models test the algebra only. They do not approximate the rates.
"""
from fractions import Fraction as F
from itertools import product, combinations

def eye(n):
    return [[F(int(i == j)) for j in range(n)] for i in range(n)]
def inverse(a):
    n = len(a)
    z = [x+y for x,y in zip(a,eye(n))]
    for j in range(n):
        k = next(i for i in range(j,n) if z[i][j])
        z[j],z[k] = z[k],z[j]
        z[j] = [v/z[j][j] for v in z[j]]
        for i in range(n):
            if i != j:
                z[i] = [v-z[i][j]*w for v,w in zip(z[i],z[j])]
    assert [r[:n] for r in z] == eye(n)
    return [r[n:] for r in z]
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def mv(a,v):
    return [dot(r,v) for r in a]

def tilt():
    tests = 0
    for n in range(4,11):
        # Cycle with nonconstant killing probability, symmetric substochastic P.
        p = [[F(0)]*n for i in range(n)]
        for i in range(n):
            j = (i+1)%n
            p[i][j] = p[j][i] = F(1,4+i%3)
        e = [1-sum(row) for row in p]
        g = inverse([[F(int(i==j))-p[i][j] for j in range(n)] for i in range(n)])
        assert mv(g,e) == [1]*n
        for k in range(1,6):
            v = [F((i*k+1)%5,30) for i in range(n)]
            assert max(mv(g,v)) < 1
            # A first-step equation with exponential holds, including killing.
            b = [[F(int(i==j))*(1-v[i])-p[i][j] for j in range(n)] for i in range(n)]
            gv = inverse(b)
            f = mv(gv,e)
            assert f == [1+x for x in mv(g,[x*y for x,y in zip(v,f)])]
            assert dot(e,[x-1 for x in f]) == dot(v,f)
            for x in range(n):
                # Solve independently with hitting x declared failure.
                m = [row[:] for row in b]
                m[x] = eye(n)[x]
                rhs = e[:]
                rhs[x] = F(0)
                avoid = mv(inverse(m),rhs)
                hit = [f[j]-avoid[j] for j in range(n)]
                assert dot(e,hit) == f[x]**2/gv[x][x]
                assert all(hit[j]*gv[x][x] == gv[j][x]*f[x] for j in range(n))
                tests += 1
    print("Poisson exponents via deleted-state comparison:",tests)

def exitprob(n,a,z,removed=()):
    # Unconditioned probability of exiting at z without touching removed sites.
    if a in removed:
        return F(0)
    left = max([0]+[i for i in removed if i < a])
    right = min([n]+[i for i in removed if i > a])
    if z == left:
        return F(right-a,right-left)
    if z == right:
        return F(a-left,right-left)
    return F(0)

def bridges():
    count = pairs = bundles = 0
    for n in range(9,18):
        g = inverse([[F(int(i==j))-F(int(abs(i-j)==1),2)
                       for j in range(1,n)] for i in range(1,n)])
        def green(a,x):
            return g[a-1][x-1]
        core = range(3,n-2)
        def miss(e,U):
            a,z = e
            return exitprob(n,a,z,U)/exitprob(n,a,z)
        types = list(product([2,n-2],[0,n]))
        for e in types:
            a,z = e
            for x in core:
                hit = 1-miss(e,[x])
                den = exitprob(n,a,z)
                assert green(a,x)*exitprob(n,x,z)/den == hit*green(x,x)
                count += 1
                for y in core:
                    if x == y:
                        continue
                    # Exact comparison with the two factors used for (4).
                    u = lambda i,j: green(i,j)/green(j,j)
                    l = u(a,y)-u(a,x)*u(x,y)
                    r = exitprob(n,y,z)-u(y,x)*exitprob(n,x,z)
                    actual = miss(e,[x])-miss(e,[x,y])
                    denom = 1-u(x,y)*u(y,x)
                    first_y = l/denom
                    first_x = (u(a,x)-u(a,y)*u(y,x))/denom
                    assert first_x+first_y == 1-exitprob(n,a,0,[x,y])-exitprob(n,a,n,[x,y])
                    assert actual == first_y*r/den
                    assert actual >= max(0,l)*r/den >= 0
                    pairs += 1
        # Inclusion-exclusion for three test sites and three independent bridges.
        sites = [3,n//2,n-3]
        for triple in product(types,repeat=3):
            sums = [F(0)]*4
            for k in range(4):
                for U in combinations(sites,k):
                    term = F(1)
                    for e in triple:
                        term *= miss(e,U)
                    sums[k] += term
            union = sums[1]-sums[2]+sums[3]
            assert 0 <= union <= 1 and sums[1]-sums[2] <= union <= sums[1]
            bundles += 1
    print("Bridge occupation identities:", count, "ordered avoidance comparisons:",pairs)
    print("Conditional union and Bonferroni comparisons:",bundles)

def cube():
    # B = {0,...,5}^3, A = {1,...,4}^3, C = {2,3}^3.
    # For each source solve 6G - adjacency G = 6 delta with zero exterior.
    n = 6
    cells = list(product(range(n),repeat=3))
    entrances = [a for a in product(range(1,n-1),repeat=3) if 1 in a or n-2 in a]
    core = list(product([2,3],repeat=3))
    # Last inside neighbor of a representative exit point per orbit.
    exits = [(i,j,0) for i in range(3) for j in range(i,3)]
    plane = list(product(range(n),repeat=2))
    m = len(plane)
    nbr = [[l for l,(a,b) in enumerate(plane) if abs(a-i)+abs(b-j) == 1]
           for i,j in plane]
    def propagate(v,w):
        return [6*v[i]-sum(v[j] for j in nbr[i])-w[i] for i in range(m)]
    def shoot(start, source):
        t = [[0]*m,start]
        for k in range(n):
            u = propagate(t[-1],t[-2])
            if source is not None and source[2] == k:
                u[plane.index(source[:2])] -= 6
            t.append(u)
        return t
    # Compute the homogeneous transfer matrix to the far exterior layer.
    mat = list(map(list,zip(*(shoot(row,None)[-1] for row in eye(m)))))
    inv = inverse(mat)
    g = {}
    directions = [(i,s) for i in range(3) for s in (-1,1)]
    for x in core+exits:
        bias = shoot([0]*m,x)[-1]
        t = shoot(mv(inv,[-v for v in bias]),x)
        assert not any(t[-1])
        vals = {a:t[a[2]+1][plane.index(a[:2])] for a in cells}
        for a in cells:
            neis = [tuple(c+s*(i==j) for j,c in enumerate(a)) for i,s in directions]
            assert 6*vals[a]-sum(vals.get(v,0) for v in neis) == 6*int(a==x)
        g[x] = vals
    count = 0
    low = F(1)
    for x,y in product(core,repeat=2):
        if x == y:
            continue
        # Green and exit column with an additional absorbing site x.
        uyx = g[x][y]/g[x][x]
        gy = g[y][y]-uyx*g[y][x]
        for z in exits:
            hz = g[z][y]-uyx*g[z][x]
            assert hz > 0
            for a in entrances:
                ay = g[y][a]-g[x][a]*g[y][x]/g[x][x]
                actual = ay*hz/(gy*g[z][a])
                bound = (g[y][a]/g[y][y]-g[x][a]/g[x][x]*g[y][x]/g[y][y])*hz/g[z][a]
                hit = g[y][a]*g[z][y]/(g[y][y]*g[z][a])
                assert 0 < bound <= actual <= hit < 1
                low = min(low,bound/hit)
                count += 1
    print("3D killed-cube pair comparisons:",count,
          "minimum lower bound relative to hitting y:",low)

if __name__ == '__main__':
    tilt()
    bridges()
    cube()
