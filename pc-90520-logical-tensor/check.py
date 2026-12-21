"""Test the original physical trilinear condition and exhaust logical bases."""
from itertools import combinations, product
from functools import lru_cache

def run(q,kind):
    F=range(q)
    def add(x,y):return (x+y)%11 if q==11 else x^y
    def neg(x):return (-x)%11 if q==11 else x
    def mul(x,y):
        if q==11:return x*y%11
        # GF(8) in the basis 1,z,z^2, with z^3=z+1
        a=0
        while y:
            if y&1:a^=x
            y>>=1
            x<<=1
            if x&8:x^=11
        return a
    def prod(seq):
        a=1
        for z in seq:a=mul(a,z)
        return a
    def total(seq):
        a=0
        for z in seq:a=add(a,z)
        return a
    def inv(z):return next(a for a in F if mul(a,z)==1)
    def rank(rows):
        m=[list(x) for x in rows]
        r=0
        for j in range(len(m[0])):
            i=next((u for u in range(r,len(m)) if m[u][j]),None)
            if i is None:continue
            m[r],m[i]=m[i],m[r]
            k=inv(m[r][j])
            m[r]=[mul(z,k) for z in m[r]]
            for i in range(r+1,len(m)):
                u=neg(m[i][j])
                m[i]=[add(x,mul(u,y)) for x,y in zip(m[i],m[r])]
            r+=1
        return r
    loc=list(range(8))
    ell=[inv(prod(add(i,neg(j)) for j in loc if j!=i)) for i in loc]+[neg(1)]
    def monomial(d,j):return [prod([i]*j) for i in loc]+[int(d==j)]
    def times(*v):return [prod(col) for col in zip(*v)]
    def pair(*v):return total(times(*v))
    assert all(pair(ell,monomial(7,j))==0 for j in range(8))
    H=[monomial(3,j) for j in range(4)]
    if kind=='irreducible':
        g=[total([mul(i,i),i if q==8 else 0,1]) for i in F]
        assert min(g)>0
    else:
        g=[mul(add(i,neg(8)),add(i,neg(8 if kind=='double' else 9))) for i in F]
        assert g.count(0)==(1 if kind=='double' else 2)
    g=g[:8]+[1]
    W=[times(g,monomial(1,j)) for j in range(2)]
    w=times(ell,list(map(inv,g)))
    Y=[times(x,y) for x in H for y in H]
    assert rank(H)==rank(H+W)==4 and rank(W)==2 and rank(Y)==7
    assert all(pair(w,b,y)==0 for b in W for y in Y)
    assert rank([[pair(w,b,y) for y in Y] for b in H])==2
    def sub(C,I):return [[x[i] for i in I] for x in C]
    for d in range(1,4):
        cases=list(combinations(range(9),d))
        assert all((rank(sub(H,I))>rank(sub(W,I)))==(d==3) for I in cases)
    assert all(rank(sub(H,I))==4 for I in combinations(range(9),4))
    # Quotient basis represented by 1,z homogenized to degree three.
    assert rank(H[:2]+W)==4
    reps={v:[add(mul(v[0],x),mul(v[1],y)) for x,y in zip(*H[:2])]
          for v in product(F,repeat=2) if v!=(0,0)}
    count=good=0
    for a,b in product(reps,repeat=2):
        if mul(a[0],b[1])==mul(a[1],b[0]):continue
        count+=1
        u,v=reps[a],reps[b]
        if pair(w,u,u,v) or pair(w,u,v,v):continue
        assert pair(w,u,u,u) and pair(w,v,v,v)
        good+=1
    assert count==(q*q-1)*(q*q-q)
    assert good==(2*(q-1)**2 if kind=='split' else 0)
    print('q',q,kind,'N 9, r 2, K 2, dZ 3, ordered bases',count,'diagonal',good)
if __name__=='__main__':
    assert __debug__
    for label in ['split','double','irreducible']:run(11,label)
    run(8,'irreducible')
