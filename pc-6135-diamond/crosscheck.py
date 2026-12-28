"""Separate audit of cap bounds, diamond coordinates, and the local exclusion.
No imports of the main certificate, no floating-point decisions.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product,combinations,permutations
from math import factorial
from collections import Counter
if not __debug__:
    raise RuntimeError("Run without -O")

def cosine(x):
    return sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(12))
def hi(x):
    return cosine(x)+x**24/factorial(24)

def caps():
    # Machin formula with the alternating-series remainder.
    def atan(x,m):
        return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(m))
    pl,pu=F('3.1415926'),F('3.1415927')
    assert pl<16*atan(F(1,5),10)-4*atan(F(1,239),11)
    assert pu>16*atan(F(1,5),11)-4*atan(F(1,239),10)
    l,h=F('0.812499'),F('0.812501')
    step=F(1,10**6)
    for u in (3,8,11):
        # Numerator is positive, bound each norm separately.
        assert (16-u-3*step)/(16+2*step)>(16-u)*F(1,16)-step
        assert (16-u+3*step)/(16-2*step)<(16-u)*F(1,16)+step
    assert (F('.312501')-l*l)/(1-l*l)<-1
    assert (h-l*l)/(1-h*h)<cosine(63*pu/180)
    assert (F('.499999')-h*h)/(1-h*h)>hi(119*pl/180)
    c=F('.86603')
    assert 2*c*c-1>F('.500001') and 2*pl*(1-c)>F('.841')
    a,b=F('.9798'),F('1.3180')
    assert cosine(a)>0 and cosine(a)**2>c*c*(1-l)/((1+l)*(1-c*c))
    assert cosine(b)>(h-c*c)/(1-c*c)
    assert 2*pu-4*a*c-2*b<F('.254')
    assert 22*F('.587')>4*pu
    assert (12*11*9+6*23+3)*step<F(1,512)
    print('angular and rounding inequalities OK')

def lattice():
    V=[x for x in product(range(-4,5),repeat=3)
       if ((all(y%2==0 for y in x) and sum(x)%4==0) or
           (all(y%2==1 for y in x) and sum(x)%4==3))]
    sq=lambda x:sum(i*i for i in x)
    T=[x for x in V if sq(x)==3]
    near=[x for x in V if sq(x)==8]
    assert Counter(sq(x) for x in V if sq(x)<=16)=={0:1,3:4,8:12,11:12,16:6}
    sub=lambda x,y:tuple(a-b for a,b in zip(x,y))
    assert set(near)=={sub(x,y) for x,y in permutations(T,2)}
    for x in T:
        assert {z for z in near if sq(sub(z,x))==3}=={sub(x,y) for y in T if y!=x}
    # Coordinate permutations and sign changes with positive sign product.
    group=[(p,d) for p in permutations(range(3)) for d in T]
    def act(g,x):
        return tuple(x[i]*sgn for i,sgn in zip(*g))
    det=lambda g: (-1)**sum(i>j for i,j in combinations(g[0],2))
    assert len({tuple(act(g,x) for x in T) for g in group})==24
    for a in T:
        stabilizer=[g for g in group if act(g,a)==a]
        for e in product([0,1],repeat=3):
            for i in range(3):
                assert sum(act(g,e)[i] for g in stabilizer)==2*a[i]*sum(x*y for x,y in zip(a,e))
                assert sum(det(g)*act(g,e)[i] for g in stabilizer)==0
        assert sum(act(g,a)[0] for g in stabilizer if det(g)==1)!=0
    print('two cosets, four shells, 24 symmetries, four stabilizers OK')

def det3(M):
    return sum(M[0][i]*(M[1][(i+1)%3]*M[2][(i+2)%3]-M[1][(i+2)%3]*M[2][(i+1)%3]) for i in range(3))
def replace_col(M,x,i):
    return [[x[k] if l==i else M[k][l] for l in range(3)] for k in range(3)]
def dot(p,q):
    return p[0]*q[0]+p[1]*q[1]+p[2]*q[2]
pop=getattr(int,'bit_count',lambda x:bin(x).count('1'))
def witnesses(edges,k):
    # Delete vertices of insufficient degree. Otherwise take a vertex of
    # minimum degree and test all cliques containing it before deletion.
    def has(H,r):
        while pop(H)>=r:
            if r==1:return True
            best=pop(H)
            left=H
            while left:
                v=left&-left
                left-=v
                adj=edges[v.bit_length()-1]&H
                d=pop(adj)
                if d<best:pick,nb,best=v,adj,d
                if d<r-1:break
            H-=pick
            if best>=r-1 and has(nb,r-1):return True
        return False
    return has((1<<len(edges))-1,k)

def replay(M):
    # Cramer's rule. Use an unpruned product partition into equal intervals.
    D=det3(M)
    if D<=0:
        assert D<0
        return []
    cramer=[tuple(det3(replace_col(M,[int(i==j) for j in range(3)],l)) for i in range(3)) for l in range(3)]
    def solve(x):return tuple(dot(c,x) for c in cramer)
    @lru_cache(None)
    def maxerr(r):return max(dot(z,solve(z)) for z in product(*[(-v,v) for v in r]))
    E=(3,-2,-5)
    extra=[u for u in product(E,repeat=3) if dot(u,solve(u))==6*D]
    D0=[D*i for i in E]
    # 21 pieces of width 1/4. Units of 1/16. All are closed.
    intervals=[(16*j,0) for j in (8,3,0)]+[(-158+4*i,2) for i in range(21)]
    # Allow wider slack 1/384 in each product comparison
    # by multiplying products by 48 below.
    scale=48*D*256
    tol=scale//384
    def point(c,r):
        q=solve(c)
        delta=maxerr(r)
        norm=dot(c,q)
        err=2*sum(abs(i)*j for i,j in zip(q,r))
        return c,r,q,delta,norm,err
    V=[]
    for box in product(intervals,repeat=3):
        p=point(*zip(*box))
        c,r,q,s,n,e=p
        if 48*(n-e)-tol<=16*scale<=48*(n+e+s)+tol:
            assert 4*48*s<5*scale
            V.append(p)
    def ok(x,y,t):
        c,r,q,s,N,e=x
        u,v,w,b,P,f=y
        a=dot(c,w)
        # Both errors in balls of squared radii s,b. Charge cross term
        # by Cauchy and 2ab <= a^2+b^2.
        rad=48*(dot(r,tuple(map(abs,w)))+dot(v,tuple(map(abs,q))))+24*(s+b)
        low,high=48*a-rad-tol,48*a+rad+tol
        if t==16:
            # Tangent lower bounds on both convex quadratic forms for
            # sum and difference. No vertex enumeration for the cross term.
            plus=abs(q[0]+w[0])*(r[0]+v[0])+abs(q[1]+w[1])*(r[1]+v[1])+abs(q[2]+w[2])*(r[2]+v[2])
            minus=abs(q[0]-w[0])*(r[0]+v[0])+abs(q[1]-w[1])*(r[1]+v[1])+abs(q[2]-w[2])*(r[2]+v[2])
            low=max(low,24*(N+P+2*a-2*plus)-16*scale-2*tol)
            high=min(high,16*scale-24*(N+P-2*a-2*minus)+2*tol)
        return low<=high and (4*low<=(4*t-63)*scale or any(low<=(t-j)*scale<=high for j in (3,8,11)))
    masks=[0]*len(V)
    for i,x in enumerate(V):
        for j in range(i):
            if ok(x,V[j],16):
                masks[i]|=1<<j
                masks[j]|=1<<i
    # Independent exact clique search on induced graphs.
    results=[]
    for r in range(len(extra)+1):
        for adds in combinations(extra,r):
            if any(dot(x,solve(y)) not in D0 for x,y in combinations(adds,2)):continue
            assert r<=3
            if r==1 and adds==((-2,-2,-2),) and all(M[i][j]==-2 for i,j in combinations(range(3),2)):continue
            vertices=(1<<len(V))-1
            for y in adds:
                Y=point(tuple(i*16 for i in y),(0,0,0))
                vertices &= sum(1<<k for k,x in enumerate(V) if ok(x,Y,11))
            # Keep original indices. Other vertices are isolated.
            k=(16,11,7,2)[r]
            if r==3:
                # Refine all surviving closed boxes once, in every nontrivial coordinate.
                pts=[point(tuple(i*16 for i in y),(0,0,0)) for y in adds]
                tight=[]
                for ix,p in enumerate(V):
                    if vertices>>ix&1:
                        for new in product(*[((a,0),) if b==0 else ((a-1,1),(a+1,1)) for a,b in zip(*p[:2])]):
                            Z=point(*zip(*new))
                            c,r0,q,s,n,e=Z
                            if 48*(n-e)-tol<=16*scale<=48*(n+e+s)+tol and all(ok(Z,Y,11) for Y in pts):
                                tight.append(Z)
                subgraph=[sum(1<<j for j,y in enumerate(tight) if i!=j and ok(x,y,16)) for i,x in enumerate(tight)]
                assert not witnesses(subgraph,3),(M,adds,len(tight))
            else:
                assert not witnesses([(m&vertices) if vertices>>j&1 else 0 for j,m in enumerate(masks)],k+1),(M,adds,len(V),pop(vertices))
            results.append(r+3)
    print('basis',M[0][1],M[0][2],M[1][2],'boxes',len(V),'cases',len(results),flush=True)
    return results

def stress_tests():
    # The centroid identity for arbitrary distorted tetrahedra, permitting
    # non-unit spacing. Omitting one chord has a detectable cost.
    X=((101,102,97),(-105,98,-99),(98,-101,-101),(-99,-100,97))
    sq=lambda u:sum(z*z for z in u)
    sub=lambda x,y:tuple(i-j for i,j in zip(x,y))
    a2=97**2
    G=sum(sq(x)-3*a2 for x in X)
    chords=[sq(sub(x,y))-8*a2 for x,y in combinations(X,2)]
    energy=sq(tuple(map(sum,zip(*X))))
    assert 4*G-sum(chords)==energy>0
    assert 4*G-sum(chords[:-1])!=energy
    assert 4*3*8==12*8 and 4*3*7!=12*8
    for w in (F('.210'),F('.216')):
        assert min(2-9*w,1-4*w,w,5*w-1,10*w-2)>=F('.05')
    assert 5*F('.2')-1==0
    assert F('.025')-10*520*F('1e-6')>F('.01')
    # Count actual multiplicities in a finite diamond fragment. Defective
    # set selected using full-star coordination and an intentional hole.
    L=set()
    for x in product(range(-9,10),repeat=3):
        if x==(0,0,0):continue
        if all(i%2==0 for i in x) and sum(x)%4==0:L.add(x)
        if all(i%2 for i in x) and sum(x)%4==3:L.add(x)
    T=[t for t in product([-1,1],repeat=3) if sum(t)%4==3]
    offsets={sub(t,v) for t,v in permutations(T,2)}
    def shift(x,t):return tuple(i+j for i,j in zip(x,t))
    first={x:{shift(x,t) if x[0]%2==0 else sub(x,t) for t in T}&L for x in L}
    second={x:{shift(x,v) for v in offsets}&L for x in L}
    clean={x for x in L if len(first[x])==4 and len(second[x])==12}
    assert clean and len(clean)<len(L)
    for x in clean:
        paths=[z for y in first[x]&clean for z in first[y] if z!=x]
        assert len(set(paths))==len(paths) and set(paths)<=second[x]
        assert len(second[x]-set(paths))==3*len(first[x]-clean)
    print('force signs, missing-chord control, weight endpoints and punctured patch OK',len(L),len(clean))

if __name__=='__main__':
    caps()
    lattice()
    stress_tests()
    counts=Counter()
    for x,y,z in product((3,-2,-5),repeat=3):
        if x>=y>=z:
            counts.update(replay(((6,x,y),(x,6,z),(y,z,6))))
    assert counts=={3:6,4:13,5:9,6:3}
    print('independent counts including all six-contact bases',sorted(counts.items()))
