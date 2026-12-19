"""Graph checks in rational arithmetic and separate finite-temperature quadrature."""
from fractions import Fraction as Q
from itertools import combinations
import numpy as np
from numpy.polynomial.legendre import leggauss,legvander

def box(m):
    # Two end squares. Two vertical columns connect the unmarked opposite corners.
    sites=[(a,b,z) for z in range(m+1) for a in range(2) for b in range(2)
           if z in (0,m) or a==b]
    edges={(i,j):1 for i,j in combinations(range(len(sites)),2)
           if sum(abs(p-q) for p,q in zip(sites[i],sites[j]))==1}
    return len(sites),edges,(1,2),(len(sites)-3,len(sites)-2)

class Grid:
    def __init__(self,n,E):
        self.n=n
        self.E=E
        g=[[Q(0)]*n+[Q(i==j) for j in range(n)] for i in range(n)]
        for (i,j),w in E.items():
            g[i][i]+=w
            g[j][j]+=w
            g[i][j]-=w
            g[j][i]-=w
        for k in range(1,n):
            h=g[k][k]
            g[k]=[v/h for v in g[k]]
            for j in range(1,n):
                if j!=k:
                    g[j]=[v-g[j][k]*b for v,b in zip(g[j],g[k])]
        self.M=[[g[i][n+j] if i*j else Q(0) for j in range(n)] for i in range(n)]
    def u(self,e,pin):
        i,j=e
        w=[row[i]-row[j] for row in self.M]
        return [v-w[pin] for v in w]
    def first(self,S,T):
        U=set()
        for i in S[1:]:
            u=self.u((i,S[0]),T[0])
            if any(u[j] for j in T):
                return
            U.update(x for x in range(self.n) if u[x])
        B={i for e in self.E if U.intersection(e) for i in e}-U
        assert set(S)<=U|B
        return tuple(sorted(U|B)),tuple(sorted(B))
    def delay(self,S,T):
        for j in range(self.n):
            pair=self.first(S,T)
            if pair is None:
                return j
            old=len(S)
            S=pair[0]
            assert len(S)>old
        raise AssertionError
    def coeff(self,e,f):
        u=self.u(e,f[0])
        if u[f[1]]:
            return u[f[1]]**2,Q(0)
        v=self.u(f,e[0])
        mid=sum(w*(u[i]-u[j])**2*((v[i]-v[j])**2+v[i]**2+v[j]**2)
                for (i,j),w in self.E.items())/2
        return Q(0),mid

def exact():
    n,E,e,_=box(0)
    f=(0,3)
    g=Grid(n,E)
    assert g.delay(e,f)==1 and g.coeff(e,f)==(0,Q(1,4))
    print("Square diagonals, K^-3 coefficient:",g.coeff(e,f)[1])
    checks=0
    for l in range(2,6):
        n,E,e,f=box(l)
        g=Grid(n,E)
        assert g.delay(e,f)==2 and g.coeff(e,f)==(0,0)
        B,C=g.first(e,f)[1],g.first(f,e)[1]
        assert g.coeff(B,C)[0]/16==Q(1,16*(2*l+2)**2)
        print("Column length",l,"K^-4 coefficient:",g.coeff(B,C)[0]/16)
        for a,b in combinations(combinations(range(n),2),2):
            k=g.delay(a,b)
            assert k==g.delay(b,a)
            c2,c3=g.coeff(a,b)
            assert (c2>0)==(k==0) and (c3>0)==(k==1)
            if k>=2:
                assert g.delay(g.first(a,b)[1],b)==k-1
            checks+=1
    print("Distinct pair comparisons with both orientations:",checks)
    n,E,e,f=box(2)
    g=Grid(n,E)
    pairs=list(combinations(range(n),2))
    tests=0
    for h in pairs:
        w=E.copy()
        w[h]=w.get(h,0)+Q(3,7)
        gp=Grid(n,w)
        for a in pairs:
            k=g.delay(a,h)
            if not k:
                continue
            for b in pairs:
                budget=min(k,g.delay(a,b))
                if budget:
                    assert gp.delay(a,b)>=budget
                    tests+=1
    print("Stability tests at added weight 3/7:",tests)

def quadrature(N,K):
    x,w=leggauss(N)
    w=w/2
    z=K*np.sqrt(2+2*x)
    # Integrating a degree-two spin between unit directions.
    a=(np.exp(z-2*K)*(-np.expm1(-2*z))/(2*z))**2
    c=(1/np.tanh(z)-1/z)**2
    prob=w*a/(w @ a)
    direct=prob @ ((x-prob @ x)*(c-prob @ c))
    H=legvander(x,N//2)
    mult=2*np.arange(H.shape[1])+1
    b=(prob @ H)
    b1=(prob*(c-prob @ c)) @ H
    g=(w*np.exp(K*(x-1))) @ H
    out=[K**3*direct]
    for l in [2,3,4,5]:
        v=mult*(g/g[0])**(2*l)
        den=v @ (b*b)
        out.append(K**4*((v @ (b1*b1))/den-((v @ (b*b1))/den)**2))
    return np.array(out)

def numerical():
    target=np.array([1/4]+[1/(16*(2*l+2)**2) for l in [2,3,4,5]])
    for K in [20.,60.,180.]:
        v=quadrature(240,K)
        alt=quadrature(320,K)
        assert np.max(abs((v-alt)/target))<1e-6
        err=np.max(abs(v/target-1))
        print("K",int(K),"scaled covariances / predictions:",*[f"{x:.6f}" for x in v/target])
        if K==180.:
            assert err<.06
def cut_tests():
    # Independent expected delays from paths of blocks through a two-column example.
    n,E,_,_=box(2)
    core=Grid(n,E)
    roots=[1,1,2,n-3,n-2,0]
    # Single-edge leaves, then a triangle and the two-edge tail attached at it.
    total=n+len(roots)+4
    aug=E.copy()
    blocks=[]
    for j,r in enumerate(roots):
        aug[r,n+j]=Q(3+j,2)
        blocks.append((r,n+j))
    h=n+len(roots)
    for e in [(n,h),(n,h+1),(h,h+1),(h+1,h+2),(h+2,h+3)]:
        aug[e]=Q(2,3)
    blocks.extend([(n,h,h+1),(h+1,h+2),(h+2,h+3)])
    tree={j:[] for j in range(total)}
    for k,b in enumerate([tuple(range(n))]+blocks):
        tree[-1-k]=list(b)
        for j in b:
            tree[j].append(-1-k)
    def path(a,b,p=-1000):
        if a==b:
            return [b]
        for v in tree[a]:
            if v!=p:
                end=path(v,b,a)
                if end:
                    return [a]+end
    def route(e):
        a=path(*e)
        return {a[i]:(a[i-1],a[i+1]) for i in range(1,len(a),2)}
    full=Grid(total,aug)
    pairs={e:route(e) for e in combinations(range(total),2)}
    def actual(a,b):
        for i in range(total+1):
            v=full.first(a,b)
            if v is None:
                return i
            if set(v[0])==set(a):
                return None
            a=v[0]
        raise AssertionError
    ct=[0]*4
    for e,f in combinations(pairs,2):
        s,t=pairs[e],pairs[f]
        shared=set(s)&set(t)
        want=None if not shared else 0
        if shared=={-1}:
            want=core.delay(s[-1],t[-1])
        assert actual(e,f)==want==actual(f,e)
        ct[-1 if want is None else want]+=1
    print("Articulation graph, delays 0/1/2/infinite:",*ct)
    assert min(ct)>0

def independent():
    # Exact integration over four independent O(3) spins via sphere pairings.
    from functools import lru_cache
    from itertools import combinations_with_replacement
    @lru_cache(None)
    def moment(edges):
        if not edges:
            return Q(1)
        i=edges[0][0]
        nbr=[b for a,b in edges if a==i]
        if len(nbr)%2:
            return Q(0)
        other=[e for e in edges if e[0]!=i]
        def contract(xs,lst):
            if not xs:
                return moment(tuple(sorted(lst)))
            val=Q(0)
            for j in range(1,len(xs)):
                x,y=sorted([xs[0],xs[j]])
                val+=contract(xs[1:j]+xs[j+1:],lst+([] if x==y else [(x,y)]))
            return val/(len(xs)+1)
        return contract(nbr,other)
    def mixed(r,b):
        for u in range(4):
            D={u}
            start={y if x==u else x for x,y in r if u in (x,y)}
            stop={y if x==u else x for x,y in b if u in (x,y)}
            while D!=start:
                D=start.copy()
                for x,y in r+b:
                    if u not in (x,y) and D.intersection([x,y]):
                        start.update([x,y])
            if D & stop:
                return True
        return False
    # Eulerian monomials of degree at most four.
    E=list(combinations(range(4),2))
    ls=[r for k in [2,3,4] for r in combinations_with_replacement(E,k) if moment(r)]
    count=[0,0]
    for red,blue in combinations_with_replacement(ls,2):
        c=moment(tuple(sorted(red+blue)))-moment(red)*moment(blue)
        assert c>=0 and (c>0)==mixed(red,blue)
        count[c>0]+=1
    print("Independent quotient checks, zero/strict:",*count)

def forest_sum(n,E):
    # Ground each spanning component. Fraction-free symmetric elimination.
    M=[[0]*n for _ in range(n)]
    for (a,b),w in E:
        M[a][a]+=w
        M[b][b]+=w
        M[a][b]-=w
        M[b][a]-=w
    unused=set(range(n))
    rows=[]
    while unused:
        layer={unused.pop()}
        while layer:
            nxt={j for i in layer for j in unused if M[i][j]}
            rows.extend(sorted(nxt))
            unused-=nxt
            layer=nxt
    prev=1
    for k,i in enumerate(rows):
        nxt=rows[k+1:]
        for u in nxt:
            for v in nxt:
                val=M[i][i]*M[u][v]-M[u][i]*M[i][v]
                assert val%prev==0
                M[u][v]=val//prev
        prev=M[i][i]
        assert prev>0
    return len(rows),prev

def uniform():
    J=[((0,1),7),((2,3),11)]
    links=[(0,2),(1,3),(1,4),(2,4),(3,5),(4,5)]
    def packets(primes):
        return [[(e,z) for i,(e,z) in enumerate(zip(links,primes)) if mask>>i&1]
                for mask in range(1<<len(links))]
    h0,t0=forest_sum(6,J)
    counts=[0]*3
    for r in packets([3,5,7,11,13,17]):
        hr,tr=forest_sum(6,J+r)
        for b in packets([37,31,29,23,19,17]):
            hb,tb=forest_sum(6,J+b)
            hu,tu=forest_sum(6,J+r+b)
            d=hr+hb-h0-hu
            assert d>=0
            if d==0:
                assert tr*tb>=t0*tu
                counts[tr*tb>t0*tu]+=1
            else:
                counts[2]+=1
    print("Forest ratios, additive equal/strict and nonadditive rank:",*counts)
    # One physical bond of weight K, two divergent even powers on a triangle.
    x,w=leggauss(320)
    poly=legvander(x,160)
    for k in [20,60,180]:
        p,q=2*k,k*k
        f=w*np.exp(k*(x-1))
        g=(f @ poly)/f.sum()
        mult=1.
        ratio=1.
        for n in range(0,min(p,160),2):
            mult*=(p-n)*(q-n)/((p+n+3)*(q+n+3))
            ratio+=(2*n+5)*mult*g[n+2]
        pred=k*p*q/(k*p+k*q+p*q)
        # Standalone degenerate example K_2,4. Integrate the four leaf tips.
        z=k*np.sqrt(2+2*x)
        a=w*(np.exp(z-2*k)*(-np.expm1(-2*z))/(2*z))**4
        a=a/a.sum()
        c=(1/np.tanh(z)-1/z)**2
        var=a @ (c-a @ c)**2
        print("K",k,"triangle ratio / forest, K_2,4 scaled / predicted:",f"{ratio/pred:.6f}",f"{64*k**4*var:.6f}")
        if k==180:
            assert abs(ratio/pred-1)<.02 and abs(64*k**4*var-1)<.04

def layers(N,k,L):
    # Nearest-layer full bipartite couplings of two spins to two spins.
    x,w=leggauss(N)
    a=np.sqrt(2+2*x)
    z=k*np.outer(a,a)
    D=np.exp(z-4*k)*(-np.expm1(-2*z))/(2*z)
    T=D*(w/2)[None,:]
    right=[np.ones_like(x)]
    for j in range(L):
        m=T @ right[-1]
        right.append(m/m.max())
    # Conditional expectation on the remaining chain modulo an additive constant.
    h=x-1
    for j in range(L):
        m=right[j]
        h=(T @ (m*h))/(T @ m+1.e-290)
        h=h-h[-1]
    prob=w*right[L]
    prob=prob/prob.sum()
    return (prob @ ((x-prob @ x)*h))*k**(L+2)*4**(2*L-1)

def ladder_tests():
    for m in range(1,10):
        E={(i,j):1 for i,j in combinations(range(2*m+2),2) if j//2-i//2==1}
        G=Grid(2*m+2,E)
        assert G.delay((0,1),(2*m,2*m+1))==m
    # At K=100 the exponentially small far endpoint stays above underflow.
    for m in [1,2,3,5,8]:
        a=layers(160,100,m)
        b=layers(220,100,m)
        print("Layers, delay",m,"K 100 scaled / predicted:",f"{a:.6f}")
        assert abs(a-b)<1e-5 and abs(a-1)<.18

if __name__=='__main__':
    exact()
    cut_tests()
    independent()
    uniform()
    ladder_tests()
    numerical()
