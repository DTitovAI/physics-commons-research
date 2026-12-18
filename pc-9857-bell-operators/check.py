"""Exact height rays, contact sets and positive circuits. Python 3.9+, standard library."""
from collections import Counter
from functools import reduce, lru_cache
from itertools import combinations, product
from math import gcd

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def prim(x):
    g = reduce(gcd,x,0) or 1
    return tuple(t//g for t in x)

def both(x):
    return tuple(-i for i in x)

def canonical(x):
    p=prim(x)
    return max(p,both(p))

@lru_cache(None)
def det(M):
    if not M:
        return 1
    return sum(((-1)**j)*x*det(tuple(r[:j]+r[j+1:] for r in M[1:]))
               for j,x in enumerate(M[0]) if x)

def perp(rows):
    return prim(tuple(((-1)**i)*det(tuple(r[:i]+r[i+1:] for r in rows))
                      for i in range(len(rows)+1)))

def rank(rows):
    basis={}
    for x in rows:
        for i,t in sorted(basis.items()):
            if x[i]:
                x=prim(tuple(a*t[i]-b*x[i] for a,b in zip(x,t)))
        if any(x):
            j=next(j for j,a in enumerate(x) if a)
            basis[j]=x
    return len(basis)

def data(counts):
    w = sorted(product(*(range(a) for a in counts)),key=lambda x:sum(i!=0 for i in x))
    D = tuple((1,)+tuple(int(x==i) for x,m in zip(o,counts) for i in range(1,m)) for o in w)
    r=len(D[0])
    S=len(D)
    l=S-r
    assert l>=1 and abs(det(D[:r]))==1
    bases=[]
    forms=set()
    for B in combinations(range(S),r):
        A=tuple(D[i] for i in B)
        z=det(A)
        if not z:
            continue
        rows=[]
        for j in range(S):
            if j in B:
                continue
            # Cramer's rule for z * (cost_j - D_j inv(A) cost_B).
            t=[0]*S
            t[j]=z
            for k,i in enumerate(B):
                t[i]=-det(A[:k]+(D[j],)+A[k+1:])
            assert all(dot(t,col)==0 for col in zip(*D))
            g=prim(t[r:] if z>0 else both(t[r:]))
            assert any(g)
            rows.append((j,g))
            forms.add(canonical(g))
        bases.append((B,rows))
    candidates=set()
    for A in combinations(sorted(forms),l-1):
        v=perp(A)
        if any(v):
            candidates.update([v,both(v)])
    def cells(c):
        tight,cl=set(),set()
        for B,rows in bases:
            if all(dot(c,f)>=0 for j,f in rows):
                face=set(B)
                for j,f in rows:
                    if dot(c,f)==0:
                        tight.add(f)
                        face.add(j)
                cl.add(tuple(sorted(face)))
        assert set().union(*map(set,cl)) == set(range(S))
        return tuple(sorted(cl)),rank(tight)
    rays={}
    for c in sorted(candidates):
        cl,k=cells(c)
        if k==l-1:
            rays[c]=cl
    print('alphabets',counts,'bases',len(bases),'hyperplanes',len(forms),'oriented candidates',len(candidates))
    print('rays by number of lower cells',sorted(Counter(map(len,rays.values())).items()))
    c=max(rays,key=lambda x:len(rays[x]))
    print('max example (gauge tail)',c,'cells',rays[c])
    print('cells for opposite',cells(both(c))[0])
    return D,rays

def circuits(rays):
    tests=[]
    l=len(next(iter(rays)))
    sizes=Counter()
    joint=Counter()
    seen=set()
    for k in range(2,l+2):
        for B in combinations(rays,k):
            if any(both(c) in B for c in B) and k>2:
                continue
            columns=tuple(zip(*B))
            for A in combinations(columns,k-1):
                u=perp(A)
                if not any(u):
                    continue
                if (min(u)>0 or max(u)<0) and all(dot(u,t)==0 for t in columns):
                    tests.append(list(zip(B,map(abs,u))))
                    sizes[k]+=1
                    joint[tuple(sorted(len(rays[c]) for c in B))]+=1
                    seen.update(B)
                break
    assert seen==set(rays)
    print('positive circuits by size',sorted(sizes.items()))
    print('alphabet profiles',sorted(joint.items()))
    return sizes,tests

def endpoint_tests():
    from fractions import Fraction as F
    # Event probabilities p(B), p(A_i), p(A_i,B), including the unchanged Z event.
    def verify(v,rows,ternary):
        assert sum(q for q,X,Y in rows)==1
        for q,X,Y in rows:
            assert q>=0 and all(0<=x<=1 for x in X+Y)
            if ternary:
                assert sum(Y[:3])==1
        for i in range(3):
            assert sum(q*X[i] for q,X,Y in rows)==F(1,2)
            for j in range(4):
                assert sum(q*Y[j] for q,X,Y in rows)==(F(1,2) if j==3 else F(1,3))
                t=sum(q*X[i]*Y[j] for q,X,Y in rows)
                if j==3:
                    goal=(1-F(4,5)*v)/4
                else:
                    cosine=1 if i==j else F(-1,2)
                    goal=(1+F(3,5)*v*cosine)/6
                assert t==goal
    t=F(5,6)
    u=F(10,11)
    rows=[]
    for j,z in product(range(3),range(2)):
        X=[(F(1,2) if i==j else 0) if z else (1 if i==j else F(3,4)) for i in range(3)]
        rows.append((F(1,6),X,[int(i==j) for i in range(3)]+[z]))
    verify(t,rows,True)
    rows=[]
    for X in product(range(2),repeat=3):
        same=len(set(X))==1
        W=F(13,44) if same else F(3,44)
        Y=([F(7 if X[0] else 10,39)]*3 if same else list(X))
        rows.append((W,list(X),Y+[int(sum(X)<2)]))
    verify(u,rows,False)
    for X in product(range(2),repeat=3):
        for j,z in product(range(3),range(2)):
            assert X[j]-z*sum(X)-(1-z)<=0
        for b,z in product(range(2),repeat=2):
            assert (X[0]-X[1])*b<=X[0]*z+(1-X[1])*(1-z)
    assert 9*t/10-F(3,4)==0 and 11*u/20-F(1,2)==0
    assert 9*u/10-F(3,4)==F(3,44)
    print('exact local models and deterministic Bell bounds: original through',t,
          'simultaneous binary through',u,'ternary excess at upper endpoint',F(3,44))

def examples(D,rays,tests):
    # Construct planes by interpolation on each contact set.
    from fractions import Fraction as F
    planes={}
    for c,cells in rays.items():
        planes[c]=[]
        full=(0,0,0,0)+c
        for cell in cells:
            B=next(B for B in combinations(cell,4) if det(tuple(D[i] for i in B)))
            A=tuple(D[i] for i in B)
            u=tuple(F(det(tuple(row[:j]+(full[i],)+row[j+1:] for row,i in zip(A,B))),det(A))
                    for j in range(4))
            assert all(dot(row,u)<=val for row,val in zip(D,full))
            assert tuple(i for i in range(8) if dot(D[i],u)==full[i])==cell
            planes[c].append(u)
    s=(1,F(1,2),F(1,2),F(1,2))
    def binary(v):
        return [v,tuple(a-b for a,b in zip(s,v))]
    def value(settings,supported=tests):
        best={c:max(sum(max(dot(u,p) for u in U) for p in meas) for meas in settings)
              for c,U in planes.items()}
        return max(F(sum(w*best[c] for c,w in z),sum(w for c,w in z)) for z in supported)
    for t in [F(0),F(5,6),F(8,9),F(10,11),F(1)]:
        trine=[(F(1,3),)+tuple((1+(F(3,5) if i==j else F(-3,10))*t)/6 for i in range(3))
               for j in range(3)]
        Z=binary((F(1,2),)+((1-F(4,5)*t)/4,)*3)
        one=value([trine,Z])
        two=value([binary(b) for b in trine]+[Z])
        if t==F(8,9):
            restricted=[z for z in tests if all(len(planes[c])==2 for c,_ in z)]
            incomplete=value([trine,Z],restricted)
            assert incomplete<=0<one
            print('at 8/9 removing ternary directions changes',one,'to',incomplete)
        assert (one>0)==(t>F(5,6))
        assert (two>0)==(t>F(10,11))
        print('max normalized circuit scores at',t,': original',one,'binary',two)

def main():
    for counts,dist,sizes in [((2,2),{2:2},{2:1}),((3,2),{2:6},{2:3,3:2}),
                              ((2,2,2),{2:14,3:8},{2:11,3:24,4:48,5:84})]:
        D,rays=data(counts)
        assert Counter(map(len,rays.values()))==dist
        got,tests=circuits(rays)
        assert got==sizes
        if len(counts)==3:
            examples(D,rays,tests)
    endpoint_tests()

if __name__=='__main__':
    main()
