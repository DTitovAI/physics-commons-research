"""Independent finite core audit. Check integer polynomials by exact evaluation."""
from itertools import combinations, product, permutations
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

def must(b):
    if not b:
        raise ValueError("finite core audit failed")

def canon(m,E):
    perms=[]
    for s,t,u,w in [(0,1,2,3),(2,3,0,1)]:
        for x in [(s,t),(t,s)]:
            for y in [(u,w),(w,u)]:
                for z in permutations(range(4,m)):
                    p=x+y+z
                    perms.append(tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in E)))
    return min(perms)

def candidates(m):
    # Choose both neighbours of each terminal, forbid side caps and twins.
    L=[tuple(combinations([j for j in range(m) if j//2!=i//2],2)) for i in range(4)]
    for a in product(*L):
        if a[0]==a[1] or a[2]==a[3]:
            continue
        if any((i in a[j])!=(j in a[i]) for i,j in combinations(range(4),2)):
            continue
        P=[(i,j) for i in range(4) for j in a[i] if i<j]
        H=list(combinations(range(4,m),2))
        for c in product(range(3),repeat=len(H)):
            L=P+[e for e,h in zip(H,c) for _ in range(h)]
            if all(sum(i in e for e in L)==4 for i in range(4,m)):
                yield tuple(sorted(L))

def linked(m,L):
    # Vertex cuts of size one, with terminals deletable.
    for v in range(m):
        seen={0,1}-{v}
        done=False
        while not done:
            r=len(seen)
            for x,y in L:
                if v not in (x,y) and seen.intersection([x,y]):
                    seen.update([x,y])
            done=(len(seen)==r)
        if seen.isdisjoint({2,3}):
            return False
    return True

def minimal(m,E):
    if not linked(m,E):
        return False
    # Delete just a simple cycle. Test every possible initial vertex.
    def good(start,u,V,unused):
        for j,(a,b) in enumerate(unused):
            if u in (a,b):
                v=a+b-u
                R=unused[:j]+unused[j+1:]
                if v==start and linked(m,R):
                    return False
                if v not in V and not good(start,v,V|{v},R):
                    return False
        return True
    return all(good(i,i,{i},E) for i in range(m))

def raw(n,E):
    # Integrate the largest-index site first, using sphere recursion.
    @lru_cache(None)
    def M(edges):
        if not edges:
            return F(1)
        v=max(y for _,y in edges)
        u=[a for a,b in edges if b==v]
        if len(u)%2:
            return F(0)
        H=list(edges)
        H.remove((u[0],v))
        ans=F(0)
        for x in u[1:]:
            J=H[:]
            J.remove((x,v))
            if x!=u[0]:
                J.append(tuple(sorted((x,u[0]))))
            ans+=M(tuple(sorted(J)))
        return ans/(n+len(u)-2)
    def val(L):
        return M(tuple(sorted(L)))
    A=((0,1),)*2
    B=((2,3),)*2
    z=F(0)
    for msk in range(1<<len(E)):
        T=tuple(e for i,e in enumerate(E) if (msk>>i)&1)
        H=tuple(e for i,e in enumerate(E) if not (msk>>i)&1)
        z+=val(A+B+T)*val(H)-val(A+T)*val(B+H)
    return z

def read():
    rows=Path(__file__).with_name("cores.txt").read_text().splitlines()
    d={}
    for i,row in enumerate(rows):
        if row.startswith("core "):
            E=tuple(tuple(map(int,g)) for g in row.split()[1:])
            m=1+max(y for _,y in E)
            cs=list(map(int,rows[i+1].split("[")[1].rstrip("]").split(",")))
            require=(cs[0]>0 and min(cs)>=0)
            must(require and len(cs)<=3*m+1)
            d[canon(m,E)]=cs
    return d

if __name__=="__main__":
    recorded=read()
    found=set()
    for m in range(4,8):
        C=set(candidates(m))
        reps={canon(m,E) for E in C}
        survivors={e for e in reps if minimal(m,e)}
        print(m,"sites",len(C),"labelled",len(reps),"classes",len(survivors),"survive")
        for E in survivors:
            # Each term after clearing has degree <= 3*m; 3*m+1 evaluations suffice.
            cs=recorded[E]
            for n in range(3,3*m+4):
                must(n**(2*m)*(n+2)**m*raw(n,E)==sum(a*(n-3)**i for i,a in enumerate(cs)))
            print("checked",3*m+1,"exact values")
            found.add(E)
    must(found==set(recorded) and len(found)==3)
