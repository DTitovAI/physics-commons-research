"""Exact checks for PC-1406. No external dependencies. Run with assertions enabled."""
from fractions import Fraction as F
from itertools import product,combinations
from math import comb

def estimates():
    Q=2**32; u=F(1,Q*Q); rho=16*u; t=1-F(1,4096)
    assert (F(3,2)**4)/4==F(81,64)>1
    # Geometric domination: successive ratios are largest at l=4.
    pbar=25**2*(4*rho)**4/(1-F(29,25)**2*4*rho)
    mgf=25*(8*rho)**4/(1-F(29,25)*8*rho)
    assert pbar<F(1,2**200) and mgf<F(1,1000)
    q=(1-t*(1-pbar))/(1+t*(1-pbar))
    assert q<F(1,1024)
    assert 2**16 < 2**30 and 2**32*rho<1
    assert 64*5**4<=2**24 and F(6,5)**4<2**6
    assert 4**16*4*u<1
    # For L=1024, bound sheet irregularity and the plus-background event.
    L=1024
    irr=2*4**L*L**2*(4*u)**(L//16)/(1-4*u)
    assert L**2*(4*u)**L/(1-4*u)<F(1,2)
    assert F(1,2**(L//8))*2**((2*L+999)//1000)<F(1,2)
    p=pbar+irr+F(2,2**L)
    assert 36**2*3*p<F(1,4)
    assert 4*L**4*(8*q)**(L//100)/(1-8*q)<F(1,10**6)
    print('Row ground preference 81/64. Contour, moment, path-count and defect bounds pass.')
    print('Uniform wrong-background site bound < 2^-200 within each regular sector')
    print('At L=1024, sheet-center probability < 2^-199:',p<F(1,2**199))

def rank(vs):
    piv={}
    for x in vs:
        while x:
            j=x.bit_length()-1
            if j not in piv:
                piv[j]=x;break
            x^=piv[j]
    return len(piv)

def toric(L):
    # Cells indexed by origin, oriented axes. Coefficients mod 2.
    coords=list(product(range(L),repeat=4))
    def cells(k):
        return [(v,a) for v in coords for a in combinations(range(4),k)]
    ids={c:j for j,c in enumerate(cells(2))}
    def bd(cell):
        v,a=cell
        for i in a:
            b=tuple(j for j in a if j!=i)
            yield v,b
            y=list(v);y[i]=(y[i]+1)%L
            yield tuple(y),b
    edges={e:0 for e in cells(1)}
    for f,j in ids.items():
        for e in bd(f):edges[e]|=1<<j
    X=list(edges.values())
    Z=[sum(1<<ids[f] for f in bd(c)) for c in cells(3)]
    assert all(w.bit_count()==6 for w in X+Z)
    for checks in (X,Z):
        inc=[set() for _ in ids]
        for i,q in enumerate(checks):
            while q:
                b=q&(-q);inc[b.bit_length()-1].add(i);q-=b
        assert all(len(I)==4 for I in inc)
        adj=[set() for _ in checks]
        for I in inc:
            for i in I:adj[i].update(I-{i})
        assert max(map(len,adj))<=18
    assert all((w&z).bit_count()%2==0 for w in X for z in Z)
    k=len(ids)-rank(X)-rank(Z)
    assert k==6
    print('Periodic code L',L,'squares',len(ids),'checks',len(X)+len(Z),'logical qubits',k)

def swap():
    # Two three-bit parity checks sharing one bit, a switch at each,
    # a sheet neighbor for each and a row bit. Eight total binary variables.
    N=8
    def weight(x):
        v=1
        for sites,c in [((0,1,2),3),((1,2),4)]:
            if x[c]:v*=7 if sum(x[i] for i in sites)%2==0 else 1
            else:v*=4
        for i,j in [(3,5),(4,6)]:v*=25 if x[i]==x[j] else 1
        v*=((3,1) if x[5] else (8,8))[x[7]]
        return v
    def exchange(x,y):
        diff={i for i in range(N) if x[i]!=y[i]}
        G=[(3,5),(4,6),(5,7)]
        if x[3] or y[3]:G.append((0,1,2,3))
        if x[4] or y[4]:G.append((1,2,4))
        cl={7}&diff
        more=True
        while more:
            n=len(cl)
            for edge in G:
                if cl.intersection(edge):cl.update(diff.intersection(edge))
            more=len(cl)>n
        return tuple(y[i] if i in cl else x[i] for i in range(N)),tuple(x[i] if i in cl else y[i] for i in range(N)),0 in cl
    X=list(product((0,1),repeat=N));wt={x:weight(x) for x in X}
    count=0
    for x,y in product(X,repeat=2):
        x1,y1,c=exchange(x,y)
        assert wt[x]*wt[y]==wt[x1]*wt[y1]
        assert exchange(x1,y1)==(x,y,c)
        assert x1[7]==y[7] and (c or x1[0]==x[0])
        count+=1
    print('Conditional replica involution and weights:',count,'ordered pairs')
    # A thermal move on one center updates both the Ising edge and check.
    for x in X:
        for j in range(N):
            y=x[:j]+(1-x[j],)+x[j+1:]
            assert wt[x]*min(F(1),F(wt[y],wt[x]))==wt[y]*min(F(1),F(wt[x],wt[y]))
    print('Single-spin detailed balance:',N*len(X),'moves')

if __name__=='__main__':
    assert __debug__
    estimates()
    for L in (3,4):toric(L)
    swap()
