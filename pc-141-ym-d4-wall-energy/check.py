"""Finite consistency checks, not a numerical test of the continuum limit."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def rank2(rows):
    pivots = {}
    for value in rows:
        while value:
            h = value.bit_length()
            if h not in pivots:
                pivots[h] = value
                break
            value ^= pivots[h]
    return len(pivots)


def shifted(x, i):
    return tuple(v + (j == i) for j, v in enumerate(x))


def edge_on_grid(edge, r):
    x, i = edge
    return any(x[j] % r == 0 for j in range(3) if j != i)


def rho(s):
    return F(9, 2*s) - F(3, 2*s**3)


def check_cube(s):
    vertices = list(product(range(s+1), repeat=3))
    edges = [(x, i) for x in vertices for i in range(3) if x[i] < s]
    faces = []
    for x, i in edges:
        for j in range(i+1, 3):
            if x[j] < s:
                faces.append(((x,i), (x,j), (shifted(x,i),j), (shifted(x,j),i)))
    wall = {e for e in edges if edge_on_grid(e, s)}
    boundary = {x for x in vertices if any(t in (0,s) for t in x)}
    forest = {(x,i) for x,i in edges if i == 2 and x[2]<s-1
              and all(0<x[j]<s for j in (0,1))}
    # Build a boundary tree by a separate graph search.
    adjacency = {x:[] for x in boundary}
    for e in wall:
        x,i = e
        y = shifted(x,i)
        adjacency[x].append((y,e))
        adjacency[y].append((x,e))
    depth = {(0,0,0):0}
    tree = set()
    queue = list(depth)
    for x in queue:
        for y,e in adjacency[x]:
            if y not in depth:
                depth[y] = depth[x]+1
                tree.add(e)
                queue.append(y)
    assert set(depth)==boundary and max(depth.values())<=3*s
    assert len(wall-tree)==6*s*s-1
    assert len(forest)==len(vertices)-len(boundary) and not (wall & forest)
    fixed = forest | tree
    interior = set(edges)-wall-forest
    assert len(interior)==2*s**3-3*s*s+1
    assert len(edges)-len(fixed)==2*s**3+3*s*s
    # The mod-2 ranks certify real ranks from below by an odd minor.
    def curl_rank(active):
        bits = {e:1<<i for i,e in enumerate(active)}
        return rank2(sum(bits.get(e,0) for e in f) for f in faces)
    assert curl_rank(interior)==len(interior)
    assert curl_rank(set(edges)-fixed)==len(edges)-len(fixed)
    for r in range(1,s+1):
        if s%r:
            continue
        variable = {e for e in edges if not edge_on_grid(e,r)}
        assert all(len({tuple(t//r for t in x) for x,i in f if (x,i) in variable})<=1
                   for f in faces)
        free_rank = curl_rank(variable)
        assert F(3*free_rank,2*s**3)==3-rho(r)
        assert F(3*(len(interior)-free_rank),2*s**3)==rho(r)-rho(s)
    print("side",s,"Dirichlet rank",len(interior),"free rank",len(edges)-len(fixed),
          "wall loops",len(wall-tree),"rho",rho(s))


def longest(w):
    return max(next((j for j in range(len(w)) if w[(k+j)%len(w)]!=w[k]),len(w))
               for k in range(len(w)))


def check_words():
    count = 0
    for n in (2,4,6,8):
        for w in product(range(3),repeat=n):
            k = longest(w)
            if k==n:
                continue
            for j in range(n):
                h = (w+w)[j:j+n//2]
                if longest(h+h[::-1])>=min(2*k,n):
                    break
            else:
                raise AssertionError((w,k))
            count += 1
    print("nonconstant cyclic words checked",count)


def check_coefficients():
    # Scalar Fourier coefficient at frequency k of the partial telescoping sum.
    for m in range(65):
        for k in range(m+3):
            z = sum((n+1)*((n==k)-(n+2==k)) for n in range(m+1))
            assert z==(1 if k==0 else 2 if k<=m else 1-k)
    assert 3*F(7,20)>1 and F(7,10)<F(73,100)<F(3,4)<F(4,5)
    assert 4-F(73,100)-F(1,10)>F(31,10)>3
    assert F(1,3)-F(1,4)==F(1,12)
    for r in range(1,200):
        assert rho(r)>=F(3,r) and rho(r)>rho(r+1)
    # A common independent sign can leave the leading law untouched
    # while changing the covariance of two separated probes by one.
    signs = list(product((-1,1), repeat=3))
    for weight in (0,1):
        for scale in (1,3,10):
            cov = F(sum((scale*x+weight*z)*(scale*y+weight*z)
                        for x,y,z in signs),len(signs))
            assert cov==weight**2
    print("kernel coefficients, exponent margins and shared-sign example passed")


if __name__ == "__main__":
    for side in range(1,9):
        check_cube(side)
    check_words()
    check_coefficients()
