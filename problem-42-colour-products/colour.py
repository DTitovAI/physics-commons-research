"""Exact contraction identities, inertia, channel classification and constructive factors."""
from checkrank import rings,pairs,tags,legs,basis,eliminate,P
from itertools import combinations,permutations
from fractions import Fraction
import sys

def shuffle(p):
    i=p.index(5)
    a,b=p[1:i],p[:i:-1]
    return [(-1)**len(b) if tuple(y for y in g if y in a)==a and
            tuple(y for y in g if y in b)==b else 0 for g in basis]
def expand(w):
    a={(0,):1}
    for i in w:
        a={k:v for p,c in a.items() for k,v in [(p+(i,),c),((i,)+p,-c)]}
    return {p+(5,):v for p,v in a.items()}
def dot(A,B):
    h=0
    for p,x in A.items():
        pi=dict(zip(p,p[1:]+p[:1]))
        for q,y in B.items():
            sig=dict(zip(q[1:]+q[:1],q))
            todo=set(legs)
            k=0
            while todo:
                j=next(iter(todo))
                k+=1
                while j in todo:
                    todo.remove(j)
                    j=pi[sig[j]]
            h+=x*y*3**k
    return h
def colour():
    words=list(permutations((1,2,3,4)))
    V=[expand(w) for w in words]
    first=[dot(V[0],x) for x in V]
    return [[first[words.index(tuple(p.index(j)+1 for j in q))] for q in words] for p in words]
def product(a,b):
    return [[x*y for y in b] for x in a]
def combine(H,F,v=1):
    return [[x+v*y for x,y in zip(a,b)] for a,b in zip(H,F)]
def pack(H):
    return [x%P for i,a in enumerate(H) for x in a[i:]]
def times(a,v):
    return [x*v for x in a]
def factors(H):
    # Unit off-diagonal two-by-two pivots followed by four square pivots.
    blocks=[]
    seq=[(23,0),(6,19),(20,12),(11,14),(16,10),(3,9),(1,15),(4,17),(22,2),(7,13)]
    for i,j in seq:
        b=H[i][j]
        assert abs(b)==1 and H[i][i]==H[j][j]==0
        x,y=H[i],H[j]
        assert all(abs(v)<=1 for v in x+y)
        blocks.append((2*b,x,y))
        H=combine(combine(H,product(x,y),-b),product(y,x),-b)
    last=(5,8,18,21)
    assert H==[[int(i in last and j in last)*(1+(i==j)) for i in range(24)] for j in range(24)]
    for i in last:
        a=H[i]
        scale=Fraction(1,a[i])
        blocks.append((scale,a,a))
        H=combine(H,product(a,a),-scale)
    assert not any(map(any,H))
    return blocks
def spectral(A):
    for i in range(24):
        assert A[i][i]>0
        A=combine(A,product(A[i],A[i]),-Fraction(1,A[i][i]))
    assert not any(map(any,A))
def main():
    K=list(map(shuffle,rings))
    C=colour()
    spectral(C)
    L=[[sum(row[i]*row[j] for row in K) for j in range(24)] for i in range(24)]
    delta=combine(C,L,-1296)
    assert all(x%1728==0 for row in delta for x in row)
    D=[[x//1728 for x in row] for row in delta]
    mats=[product(row,row) for row in K]
    for i,j in pairs:
        mats.append(combine(product(K[i],K[j]),product(K[j],K[i])))
    assert all(tags.count(tag)==6 for tag in combinations(legs,2))
    for k in legs:
        a=[m for m,tag in enumerate(tags) if k in tag]
        assert sorted(v for m in a for v in pairs[m])==list(range(60))
        t=combine(D,D)
        for m in a:
            t=combine(t,mats[60+m],-1)
        assert not any(map(any,t))
    pv,_=eliminate([pack(H) for H in mats])
    print('channel map rank',len(pv),'mod',P)
    assert len(pv)==145
    terms=factors(D)
    H=[[0]*24 for _ in range(24)]
    for z,x,y in terms:
        H=combine(H,combine(product(x,y),product(y,x)),Fraction(z,2))
    assert H==D
    assert len(terms)==14
    print('6 perfect matchings, 30 interferences each')
    print('full inertia (24,0), correction inertia (14,10)')
    print('rational correction decomposition verified:',len(terms),'products')
    if '--show' in sys.argv:
        def linear(x):
            return ' + '.join(f'({c})A{i}' for i,c in enumerate(x) if c)
        for z,x,y in terms:print(f'{z} * ({linear(x)}) * ({linear(y)})')
        for i,(a,b) in enumerate(pairs):
            if 0 in tags[i]:print(rings[a],rings[b])
if __name__=='__main__':
    if not __debug__:raise SystemExit("enable assertions")
    main()
