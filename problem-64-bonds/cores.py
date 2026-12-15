"""Two-even-arm finite residue. Enumerate reduced graphs and check all n>=3 exactly."""
from itertools import product, permutations
from collections import Counter
from math import comb

def require(b):
    if not b:
        raise ArithmeticError("terminal-core check failed")

def generate(m):
    # Terminals have degree 2, interior sites degree 4.
    def visit(i,lo,deg,edges):
        if i==m:
            yield tuple(edges)
        elif not deg[i]:
            yield from visit(i+1,i+2,deg,edges)
        else:
            for j in range(lo,m):
                if deg[j] and (edges[-2:]!=[(i,j),(i,j)]):
                    d=deg[:]
                    d[i]-=1
                    d[j]-=1
                    yield from visit(i,j,d,edges+[(i,j)])
    yield from visit(0,1,[2]*4+[4]*(m-4),[])

def reducible(E):
    for i,j in [(0,1),(2,3)]:
        a,b=([u+v-x for u,v in E if x in (u,v)] for x in (i,j))
        if j in a or a[0]==a[1] or b[0]==b[1] or sorted(a)==sorted(b):
            return True
    return False

def orbit(m,E):
    for a,b,c,d in ((0,1,2,3),(2,3,0,1)):
        for s,t,z in product([(a,b),(b,a)],[(c,d),(d,c)],permutations(range(4,m))):
            p=s+t+z
            yield tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in E))

def linkage(E):
    # Directly enumerate disjoint terminal paths, allowing either destination.
    def paths(u,v,blocked):
        if u==v:
            yield blocked
            return
        for x,y in E:
            if u in (x,y):
                j=x+y-u
                if j not in blocked:
                    yield from paths(j,v,blocked|{j})
    for c,d in [(2,3),(3,2)]:
        for used in paths(0,c,{0,1,d}):
            if next(paths(1,d,used-{d}),None) is not None:
                return True
    return False

def splits(E):
    # Edge occurrences are distinct. Include empty and full.
    for bits in product((0,1),repeat=len(E)):
        a=tuple(e for e,b in zip(E,bits) if b)
        par=0
        for u,v in a:
            par^=(1<<u)|(1<<v)
        if not par:
            yield a,tuple(e for e,b in zip(E,bits) if not b)

def moment(m,E):
    # Return terms with weights c*n^j/(n+2)^k by spherical integration.
    parts=[]
    l=h=0
    for i in range(m):
        inc=[r for r,e in enumerate(E) if i in e]
        if inc:
            require(len(inc) in (2,4))
            l+=1
            h+=int(len(inc)==4)
            opts=[]
            for j in range(1,len(inc)):
                rest=inc[1:j]+inc[j+1:]
                opts.append([(inc[0],inc[j])]+([tuple(rest)] if rest else []))
            parts.append(opts)
    H=Counter()
    for state in product(*parts):
        groups=[{i} for i in range(len(E))]
        for L in state:
            for i,j in L:
                a,b=groups[i],groups[j]
                if a is not b:
                    both=a|b
                    for t in both:
                        groups[t]=both
        k=len({min(g) for g in groups})
        H[k-l,h]+=1
    return H

def polynomial(m,E):
    # Clear by n^(2*m)*(n+2)^m. Translate n=3+x in each term.
    A=((0,1),)*2
    B=((2,3),)*2
    out=Counter()
    for a,b in splits(E):
        for sign,L,R in [(1,a+A+B,b),(-1,a+A,b+B)]:
            for (i,k),v in moment(m,L).items():
                for (j,t),w in moment(m,R).items():
                    d,e=2*m+i+j,m-k-t
                    require(min(d,e)>=0)
                    for r in range(d+1):
                        for s in range(e+1):
                            out[r+s]+=sign*v*w*comb(d,r)*comb(e,s)*3**(d-r)*5**(e-s)
    while out and out[max(out)]==0:
        del out[max(out)]
    require(out[0]>0 and min(out.values())>=0)
    return [out[j] for j in range(max(out)+1)]

if __name__=="__main__":
    for m in range(4,8):
        cnt=raw=0
        done=set()
        for E in generate(m):
            if reducible(E):
                continue
            raw+=1
            if E in done:
                continue
            done.update(orbit(m,E))
            if not linkage(E) or any(linkage(a) for a,b in splits(E) if b):
                continue
            cnt+=1
            print("core"," ".join(str(i)+str(j) for i,j in E))
            print("translated coefficients",polynomial(m,E))
        print(m,"sites",raw,"labelled candidates",cnt,"surviving types")
        require(cnt==int(m>=5))
