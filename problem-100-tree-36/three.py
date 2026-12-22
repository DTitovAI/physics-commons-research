"""Exact check for the irreducible four-leg stabilizer contraction, Python 3.9+."""
from check import *
def contract(tabs):
    g,h=tabs
    def step(a,b,c):
        vals=[sum(a[j]*b[k]*c[l] for j,(k,l) in enumerate(uv)) for uv in pairs]
        div=gcd(*vals) or 1
        return tuple(v//div for v in vals)
    pairs=[tuple(zip(p,q)) for p,q in zip(g,h)]
    return step
def run3(certificate,ternary):
    perms=group()
    keys=range(9)
    coords=list(product(range(3),repeat=2))
    plus=[tuple(idx(x+u,y+v) for x,y in coords) for u,v in coords]
    minus=[tuple(idx(x-u,y-v) for x,y in coords) for u,v in coords]
    step=contract((plus,minus))
    seeds=list(map(tuple,certificate['orbits']))
    orbits=[orbit(x,perms) for x in seeds]
    rays=sorted(set().union(*orbits))
    # A reflection extends SL to GL and accounts for transposed legs.
    require(all(tuple(v[idx(x,-y)] for x,y in coords) in o for v,o in zip(seeds,orbits)),'reflection')
    lines=[[[idx(x,y) for x,y in coords if (a*x+b*y)%3==c] for c in range(3)]
            for a,b in [(1,0),(0,1),(1,1),(1,2)]]
    require(all(tuple(int(j in l) for j in keys) in rays for d in lines for l in d),'lines')
    def free(v):
        return sum(min(sum(v[j] for j in line) for line in direction) for direction in lines)>=sum(v)
    reps=[set(min(tuple(z[j] for j in p) for p in plus) for z in o) for o in orbits]
    good=set()
    for z,d,terms in ternary:
        require(ints(z) and type(d)==int and d>0,'target')
        acc=[0]*9
        for j,h in terms:
            require(type(j)==type(h)==int and 0<=j<len(rays) and h>0,'weights')
            for i in keys:acc[i]+=h*rays[j][i]
        require(acc==[d*u for u in z],'wrong coefficients')
        good.add(tuple(z))
    bad=set()
    count=st=zero=0
    for i,a in enumerate(seeds):
        for j in range(i,len(seeds)):
            tail=set().union(*orbits[j:])
            for b in reps[j]:
                for c in tail:
                    z=step(a,b,c)
                    count+=1
                    require(sum(z)>0 or not any(z),'nonpositive trace')
                    if free(z):
                        st+=1
                        if not any(z):zero+=1
                    else:bad.add(z)
    found=set()
    while bad:
        v=bad.pop()
        o=orbit(v,perms)
        require(min(o) in good,'missing decomposition')
        found.add(min(o))
        bad.difference_update(o)
    require(found==good,'unused or duplicate targets')
    print('ternary representatives',count,'free including zero',st,'zero',zero,'exact identities',len(found),'PASS')
if __name__=='__main__':
    here=Path(__file__).resolve().parent
    g=json.loads((here/'cone.json').read_text())
    run(g)
    run3(g,json.loads((here/'ternary.json').read_text()))
