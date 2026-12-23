"""Rational and finite graph diagnostics for the error-tree estimate."""
from fractions import Fraction as Q
from itertools import product, combinations
from random import Random
from collections import defaultdict, deque
assert __debug__
a,b,p=Q(23,50),Q(11,20),Q(1,613)
U,V=1/(1-a),1/(1-b)
K=(1+U)*(1+V)*(U+V-1)-1
overlap=(V+a)*U**2-1+2*U*V+b*V
L=2*K-overlap
D=K*K-overlap**2/2
R=Q(7,2)
x=p/(a*b*b)
gap=R-1-x*L*R-x*x*D*R*R
assert (K,overlap,L,D)==(Q(178778,6561),Q(115808,6561),Q(241748,6561),Q(25255826852,43046721))
assert gap==Q(79585876678879805,250563284231373023922)>0
assert 3*p*R*U**2<Q(59,1000)
assert 1+x*2*K*R+x*x*K*K*R*R>R
print("supersolution slack",gap,"failure upper bound",3*p*R*U**2)

def cost(c,s,z):
    k=3-c-s
    assert z[c]<=1 and z[s]>=-1
    i=int(z[c]==1)
    j=int(z[s]==-1)
    t=z[k]+i-j
    A,B=z[s]+j+max(t,0),-z[c]+i+max(-t,0)
    assert min(A,B)>=0 and A-B==sum(z)
    return A,B

axes=range(3)
zero=(0,0,0)
def step(z,i):
    return tuple(t+(k==i) for k,t in enumerate(z))
def sub(v,w):
    return tuple(t-u for t,u in zip(v,w))
def layer(t):
    return [(i,j,t-i-j) for i in range(t+1) for j in range(t+1-i)]

# Local bound with c=0, s=1. Axis permutations give the other choices.
count=0
for i,j,k in product(axes,repeat=3):
    if len({i,j,k})>2:continue
    subsidy=2-int(i==0)-int(j==1)-int(k==2)
    z=sub(step(zero,i),step(zero,j))
    for u,v,w,y in product(range(7),repeat=4):
        A,B=cost(0,1,(z[0]-w,z[1]+u,z[2]+v-y))
        assert A<=u+v+subsidy and B<=w+y+subsidy
        count+=1
print("local cost cases",count)

def weight(z,s):
    if z==zero or z[0]>1 or z[s]<-1:return Q(0)
    A,B=cost(0,s,z)
    return a**A*b**B
# Directly sum a box for overlap, including negative transverse coordinates.
for n in (1,3,12):
    box=list(product(range(-n,2),range(-1,n+1),range(-1,n+1)))
    actual=sum(min(weight(z,1),weight(z,2)) for z in box)
    u=sum(a**i for i in range(n+1))
    v=sum(b**i for i in range(n+1))
    assert actual==(v+a)*u*u-1+2*u*(b*v+1)+b*b*v+b
    if n==3:
        window=list(product(range(-n,2),range(-n,n+1),range(-n,n+1)))
        wts=[(weight(z,1),weight(z,2)) for z in window if z!=zero]
        k=sum(u for u,v in wts)
        assert sum(max(u,v) for u,v in wts)==2*k-actual
        assert sum(max(u*y,v*x0) for (u,v),(x0,y) in combinations(wts,2))<=k*k-actual**2/2
print("overlap and unordered assignments passed")

def connected(start,edges):
    seen={start}
    todo=[start]
    while todo:
        u=todo.pop()
        for v in edges[u]:
            if v not in seen:
                seen.add(v)
                todo.append(v)
    return seen

def verify(edges):
    # Edges in the full light cone are restricted to the root component.
    if zero not in edges:return None
    reached=connected(zero,edges)
    und={v:set() for v in reached}
    for v in reached:
        for w in edges[v]:
            und[v].add(w)
            und[w].add(v)
    # tokens at each vertex are (pole index, colour, ordinary step count)
    tokens=defaultdict(list)
    tokens[zero]=[(0,s,0) for s in axes]
    first=[None]
    for v in sorted(reached,key=lambda y:(sum(y),y)):
        if not edges[v]:continue
        left,right=edges[v]
        for y in edges[v]:und[y].remove(v)
        del und[v]
        for pole,s,t in tokens.pop(v,[]):
            nxt=next(y for y in edges[v] if y[s]==v[s])
            tokens[nxt].append((pole,s,t+1))
        part=connected(left,und)
        if right not in part:
            sent={s for y in part for _,s,_ in tokens.get(y,[])}
            choices=[]
            for s in axes:
                y=right if s in sent else left
                tokens[y].append((len(first),s,0))
                choices.append(sub(y,v).index(1))
            first.append(choices)
    assert len(und)==len(first) and set(tokens)==set(und)
    result={}
    bipartite=defaultdict(set)
    for y,z in tokens.items():
        assert sorted(s for _,s,_ in z)==[0,1,2] and not edges[y]
        for pole,s,t in z:
            result[pole,s]=(y,t)
            bipartite[pole].add(y)
            bipartite[y].add(pole)
    component=connected(0,bipartite)
    poles=sorted(i for i in component if isinstance(i,int))
    sites={i for i in component if isinstance(i,tuple)}
    assert len(poles)==len(sites)
    m=len(sites)
    deficit=sum(2-sum(first[i][s]==s for s in axes) for i in poles if i)
    costs=[sum(result[i,s][1] for i in poles) for s in axes]
    assert sum(costs)==3*(m-1-deficit)
    c=costs.index(min(costs))
    start,t=result[0,c]
    assert start[c]==0 and sum(start)==t
    arrows=defaultdict(dict)
    for i in poles:
        for s in axes:
            if s==c:continue
            y,z=result[i,s][0],result[i,c][0]
            assert s not in arrows[y]
            arrows[y][s]=z
    A,B=t,0
    todo=deque([start])
    visited={start}
    while todo:
        y=todo.popleft()
        assert len(arrows[y])==2
        for s,z in sorted(arrows[y].items()):
            if z in visited:continue
            da,db=cost(c,s,sub(z,y))
            A+=da
            B+=db
            todo.append(z)
            visited.add(z)
    assert visited==sites and A<=m-1 and A+B<=3*(m-1)-deficit
    return m,len(und),len(reached)

def evolve(sites,errors,rng=None):
    edges={}
    for v in reversed(sites):
        if v in errors:edges[v]=[]
        else:
            children=[step(v,i) for i in axes if step(v,i) in edges]
            if len(children)<2:continue
            if rng:rng.shuffle(children)
            edges[v]=children[:2]
    return verify(edges)

small=sum((layer(t) for t in range(3)),[])
assert len(small)==10
cases=[]
for bits in product((0,1),repeat=len(small)):
    ans=evolve(small,{y for y,z in zip(small,bits) if z})
    if ans:cases.append(ans)
print("three-layer masks",2**len(small),"bad roots",len(cases))
# Deliberately choose dense errors and random pairs to stress merging.
rng=Random(2917)
long=sum((layer(t) for t in range(12)),[])
for trial in range(600):
    errors={v for v in long if v!=zero and (sum(v)==11 or rng.randrange(16)==0)}
    cases.append(evolve(long,errors,rng))
assert max(i for i,j,k in cases)>10
assert any(k>2*j for i,j,k in cases)
print("additional forced-boundary tests",600,"largest selected error set",max(i for i,j,k in cases))
print("finite checks passed")
