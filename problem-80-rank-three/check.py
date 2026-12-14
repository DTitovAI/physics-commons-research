"""Direct integer four-photon expansion, Gram ranks and count-tail checks."""
from fractions import Fraction as F
from collections import defaultdict
from math import factorial, prod, comb
from itertools import combinations, combinations_with_replacement

if not __debug__:
    raise RuntimeError("Enable assertions")


def occupation(columns):
    r = {():1}
    for c in columns:
        z = defaultdict(int)
        for k,v in r.items():
            for i,h in enumerate(c):
                if h:
                    z[tuple(sorted(k+(i,)))] += v*h
        r = z
    return r


def factor(r):
    return prod(factorial(r.count(i)) for i in set(r))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def rank(rows):
    rows = [list(map(F,row)) for row in rows]
    r = 0
    for k in range(4):
        p = next((x for x in rows if x[k]),None)
        if p is not None:
            r += 1
            rows.remove(p)
            rows = [[p[k]*a-x[k]*b for a,b in zip(x,p)] for x in rows]
    return r


def tails(b,h):
    # Every subset, compared to the normalized four-boson experiment.
    n = len(b)
    d = dot(b,b)
    assert dot(h,h)==d and dot(b,h)==0
    occ = occupation([b,b,h,h])
    for mask in range(1 << n):
        E = [i for i in range(n) if mask>>i & 1]
        v = F(sum(b[i]**2 for i in E),d)
        z = F(sum(h[i]**2 for i in E),d)
        k = F(sum(b[i]*h[i] for i in E),d)**2
        q = sum(F(w*w*factor(r),4*d**4) for r,w in occ.items()
                if sum(i in E for i in r)>=3)
        assert q == 2*(v+z)*(v*z+2*k)-3*((v*z)**2+4*v*z*k+k*k)
        L = v*z+(1-v)*(1-z)/2
        if L>F(1,2):
            assert q >= L+(2-v-z)/12
    return 1 << n


def test(name,cols,r):
    n = len(cols[0])
    norm = [dot(c,c) for c in cols]
    assert min(norm)>0 and len(set(norm[:4]))==1
    assert all(dot(a,b)==0 for a,b in combinations(cols,2))
    rows = list(zip(*cols))
    assert r==rank([row[:4] for row in rows if any(row[4:])])
    seen = {0}
    for _ in rows:
        seen |= {j for j,v in enumerate(rows) if any(dot(v[:2],rows[i][:2]) for i in seen)}
    assert len(seen)==n
    V = [occupation([cols[i],cols[j],*cols[4:]]) for i in (0,1) for j in (2,3)]
    den = 2*norm[0]**2*norm[4]*norm[5]
    total,succ = [0]*4,[0]*4
    count = 0
    for key in combinations_with_replacement(range(n),4):
        count += 1
        x,y,z,w = [p.get(key,0) for p in V]
        weights = [t*t*factor(key) for t in (x+w,x-w,y+z,y-z)]
        for i,f in enumerate(weights):
            total[i]+=f
            if f==sum(weights):
                succ[i]+=f
    assert total==[den]*4 and max(succ)==den and count==comb(n+3,4)
    score = F(sum(succ),4*den)
    if r==3:
        assert score<F(5,8)
    else:
        assert score==F(5,8)
    print(name,"modes",n,"rank",r,"connected A yes","patterns",count,
          "success",*[str(F(x,den)) for x in succ],"mean",score)


def pair(name,U,V,split):
    # Integer columns, normalized separately. The two ports have the same
    # input column norm.
    l,r = len(U[0]),len(V[0])
    a,b,h = U
    p,q,k = V
    cols = [a+p,b+q,a+[-x for x in p],b+[-x for x in q]]
    cols += [h+[0]*r,[0]*l+k] if split else [h+k,h+[-x for x in k]]
    test(name,cols,3)


def house(z):
    d = dot(z,z)
    return [[int(i==j)*d-2*z[i]*z[j] for i in range(len(z))] for j in range(3)]


if __name__=="__main__":
    # Bo Chen, #857, section 3. The two final rows are helper-free.
    G = [[1,0,0,1,1,1],[1,0,0,1,-1,-1],[0,1,-1,0,1,-1],
         [0,1,-1,0,-1,1],[1,1,1,-1,0,0],[1,-1,-1,-1,0,0]]
    test("rank-two reference",list(zip(*G)),2)
    H = [[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1]]
    inputs = [H,house([1,1,1]),house([1,2,1,3,1]),house([1,2,4,3,5,1])]
    N=0
    for idx,V in enumerate(inputs):
        # A rational rotation of two rows touching a, leave b on the final row.
        d = [2,3,16,56][idx]
        U = [[3*d,4*d,0],[0,0,5*d],[4*d,-3*d,0]]
        V = [[5*x for x in c] for c in V]
        assert dot(V[0],V[0])==(5*d)**2
        N+=tails(V[1],V[2])
        for split in [True,False]:
            pair(("split" if split else "bunched")+str(idx),U,V,split)
    # L>1/2 branch. The helper has a small but nonzero projection on
    # both rows supporting a. Rotate h towards an orthogonal spare mode.
    V = [[0,0,100,100,75,75],[120,120,21,21,-28,-28],
         [120,-120,28,-28,21,-21]]
    N+=tails(V[1],V[2])
    U = [[125,125,0,0],[0,0,125,125],[125,-125,0,0]]
    pair("large-overlap",U,V,False)
    # Rotate both signal bases, keeping the singlet. The original third
    # (middle-axis) triplet now mixes with another label.
    def turn(T):
        x,y,h = T
        return [[3*i+4*j for i,j in zip(x,y)],[-4*i+3*j for i,j in zip(x,y)],
                [5*i for i in h]]
    pair("rotated",turn(U),turn(V),False)
    print("count subsets",N)
