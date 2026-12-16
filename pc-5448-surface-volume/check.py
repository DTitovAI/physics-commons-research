"""Finite stress tests for the deterministic and distributional steps of PC-5448."""
from itertools import product
from math import erf, sqrt, log, exp, isclose

def lattice(shape):
    vertices=list(product(*map(range,shape)))
    face=[set() for _ in vertices]
    star=[set() for _ in vertices]
    for i,x in enumerate(vertices):
        for j,y in enumerate(vertices):
            diff=[abs(a-b) for a,b in zip(x,y)]
            if max(diff)==1: star[i].add(j)
            if sum(diff)==1: face[i].add(j)
    return vertices,face,star

def parts(indices,edges):
    rest=set(indices)
    while rest:
        a=rest.pop()
        seen={a}
        todo=[a]
        while todo:
            x=todo.pop()
            fresh=edges[x]&rest
            seen.update(fresh)
            rest.difference_update(fresh)
            todo.extend(fresh)
        yield seen

def contacts(shape):
    v,face,star=lattice(shape)
    count=0
    def span(s):
        return max(max(t)-min(t) for t in zip(*(v[i] for i in s)))
    for ls in product([1,2,3],repeat=len(v)):
        tracks=[max((span(c) for c in parts([i for i,x in enumerate(ls) if x&col],face)),default=0)
                for col in (1,2)]
        m=min(tracks)
        if not m: continue
        both={i for i,x in enumerate(ls) if x==3 or any(ls[j]!=x for j in face[i])}
        # Check the stronger span bound when both colours are long.
        assert max((span(c) for c in parts(both,star)),default=-1)>=m,(ls,tracks)
        count+=1
    print('tile array',shape,'assignments',3**len(v),'both with positive span',count)

def holes():
    shape=(4,4)
    v,face,star=lattice(shape)
    full=set(range(len(v)))
    rim={i for i,x in enumerate(v) if min(x)==0 or max(x)==3}
    def trapped(excluded):
        return set().union(*(c for c in parts(full-excluded,face) if not c&rim))
    count=0
    for ls in product([False,True],repeat=len(v)):
        bad={i for i,x in enumerate(ls) if x}
        inside=trapped(bad)
        if not inside: continue
        covered=set()
        for a in parts(bad,star):
            fill=a|trapped(a)
            assert len(fill)<=len(a)**2
            covered|=fill
        assert inside<=covered
        count+=1
    print('4x4 binary arrays',2**len(v),'with enclosed sites',count)

def marks():
    cdf=lambda x:(1+erf(x/sqrt(2)))/2
    worst=0
    for delta,k in product((0.01,0.2,2.),(1,2,8,64)):
        last=0
        for t in range(-80,81):
            x=t/20
            ratio=cdf(x)/cdf(x+delta)
            v=exp(log(ratio)/k)
            assert last<=v+1e-14
            last=v
            err=abs(cdf(x+delta)*v**k-cdf(x))
            assert err<1e-13 and 1-v+1e-14>=(1-ratio)/k
            worst=max(worst,err)
    # A wrong use of the unsplit CDF in every round changes the marginal.
    assert abs(cdf(1)*(cdf(0)/cdf(1))**8-cdf(0))>0.4
    print('normal marginal and thinning inequality',12*161,'tests, error below 1e-13')
    print('unsplit-CDF negative control detected')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use Python without optimization')
    marks()
    for s in [(3,3),(2,2,2),(2,4)]: contacts(s)
    holes()
