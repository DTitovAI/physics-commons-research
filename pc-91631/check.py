"""Local finite tests of active averaging. Python 3, standard library."""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations, product

e=[(1,0),(0,1),(1,-1)]
V=frozenset(product(range(4),repeat=2))
edge=lambda a,b: tuple(sorted((a,b)))
def shift(a,d):
    return a[0]+d[0],a[1]+d[1]
adj={v:set() for v in V}
for a in V:
    for d in e:
        b=shift(a,d)
        if b in V:
            adj[a].add(b)
            adj[b].add(a)
rhombi=[]
for a in V:
    for d,h in combinations(e,2):
        b,c=shift(a,d),shift(a,h)
        z=shift(b,h)
        R={a,b,c,z}
        if R<=V:
            rhombi.append((R,{edge(a,b),edge(c,z)},{edge(a,c),edge(b,z)}))

def fills(left):
    if not left:
        yield frozenset()
        return
    a=min(left)
    for b in sorted(left&adj[a]):
        for f in fills(left-{a,b}):
            yield f|{edge(a,b)}

X=frozenset(p for p in V if p[0]!=3)
Y=frozenset(p for p in V if p[0]!=0)
def atom(f,W):
    if any(R<=W and (a<=f or b<=f) for R,a,b in rhombi):
        return ('active',frozenset((a,b) for a,b in f if a not in W or b not in W))
    return ('fixed',f)

def project(atoms,values):
    sums=defaultdict(int)
    counts=defaultdict(int)
    for a,v in zip(atoms,values):
        sums[a]+=v
        counts[a]+=1
    return [v-Q(sums[a],counts[a]) for a,v in zip(atoms,values)]

def nested(small,big):
    table={}
    for x,y in zip(small,big):
        assert table.setdefault(x,y)==y

def boxes():
    border=sorted(V-{(1,1),(1,2),(2,1),(2,2)})
    count=states=moves=dead=nontrivial=diffs=control=0
    for bits in range(0,13,2):
        for removed in combinations(border,bits):
            fs=list(fills(V-set(removed)))
            if not fs:
                continue
            count+=1
            states+=len(fs)
            idx={f:i for i,f in enumerate(fs)}
            ax,ay,au=([atom(f,W) for f in fs] for W in (X,Y,V))
            nested(ax,au)
            nested(ay,au)
            # Dropping the support condition may give a common vector even after centering.
            bad=[int(a[0]=='fixed') for a in au]
            if 0<sum(bad)<len(fs):
                w=[t-Q(sum(bad),len(fs)) for t in bad]
                assert any(w) and not any(project(ax,w)) and not any(project(ay,w))
                control+=1
            values=[(i+1)**2 for i in range(len(fs))]
            gu=project(au,values)
            if any(gu):
                nontrivial+=1
            for small in (ax,ay):
                gx=project(small,values)
                assert project(small,gu)==gx
                assert project(au,gx)==gx
                rem=sum((x-y)**2 for x,y in zip(gu,gx))
                assert rem==sum(x*x for x in gu)-sum(x*x for x in gx)
                assert sum(v*v for v,t in zip(gu,small) if t[0]=='fixed')<=rem
                diffs+=1
            for i,f in enumerate(fs):
                assert (au[i][0]=='fixed')==all(a[i][0]=='fixed' for a in (ax,ay))
                if au[i][0]=='fixed':
                    dead+=1
                for R,a,b in rhombi:
                    if a<=f or b<=f:
                        j=idx[f^(a|b)]
                        assert au[i]==au[j]
                        assert (R<=X and ax[i]==ax[j]) or (R<=Y and ay[i]==ay[j])
                        assert gu[i]-gu[j]==values[i]-values[j]
                        moves+=1
    assert moves%2==0 and nontrivial and dead
    assert control>0
    print("Mixed fibers with a common centered inactive indicator: %d"%control)
    print("Open 4x4 boxes with boundary deletions: %d fillable, %d nonzero active variances"%(count,nontrivial))
    print("Fillings: %d, inactive: %d, undirected lozenge flips: %d"%(states,dead,moves//2))
    print("Exact projection, collar difference and inactive remainder tests: %d"%diffs)

def angles():
    # Check a conservative numerical specialization of the analytic cosine bound.
    delta=Q(1,10000)
    assert Q(12,13)**120<delta
    M=Q(101,100)
    assert M*M*(1-delta)>1
    cosine=Q(1,100)*M*M+(M+1)**2*delta+2*M*M*delta+2*M/100
    assert cosine<Q(1,2)
    assert cosine<Q(1,20)
    print("At ratio error <=1/100 and 120 planting boxes the cosine is below 1/20.")
    sizes=0
    for n in range(100,1701):
        for p in range((145*n+99)//100,155*n//100+1):
            assert 6*(p-n)>=p and 100*(2*n-p)>=45*n and 2*n-p>=10
            sizes+=1
    print("Two central splits: %d integer side pairs"%sizes)

if __name__=='__main__':
    boxes()
    angles()

