"""Angular bracket test. All indices are zero based in this file."""
from itertools import combinations
pairs=list(combinations(range(5),2))
def fields(p,v):
    a,b,d,e,c=v
    b=p*b
    e=p*e
    det=(a+b)*(d+e)+c*(a+b+d+e)
    x=a*(d+e)+c*(a+d)
    y=d*(a+b)+c*(a+d)
    return [[det-x,-x,0,0,y-x],[0,0,det-y,-y,x-y]]
def lift(v,f):
    b,e,c=v[1],v[3],v[4]
    u,w=f[1],f[3]
    return list(f)+[v[i]*f[j]-v[j]*f[i] for i,j in pairs]+[
        -2*(b*b*u+e*e*w)+(c-b-e)*(e*u+b*w)]


from itertools import product
from functools import lru_cache
def words(k):
    return (''.join(w) for w in product("01",repeat=k))
@lru_cache(None)
def splits(w):
    if not w:return [('', '')]
    c=w[0]
    return [(c+a,b) for a,b in splits(w[1:])]+[(a,c+b) for a,b in splits(w[1:])]
@lru_cache(None)
def expand(w):
    if len(w)==1:return [(w,1)]
    return [(w[0]+v,s)for v,s in expand(w[1:])]+[(v+w[0],-s)for v,s in expand(w[1:])]
class Jet:
    span=[]
    def __init__(self,j): self.j=j
    def __add__(self,t):
        if type(t) is int:
            if t==0:return self
            return Jet({**self.j,'':self.j['']+t})
        a,b=self.j,t.j
        return Jet({w:a[w]+b[w] for w in Jet.span})
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,t):return self+(-t)
    def __mul__(self,t):
        a=self.j
        if type(t) is int:return Jet({w:a[w]*t for w in Jet.span})
        b=t.j
        return Jet({w:sum(a[x]*b[y] for x,y in splits(w)) for w in Jet.span})
    __rmul__=__mul__
def rows(p,x,depth=6):
    v=[Jet({'':t}) for t in x]
    Jet.span=['']
    for k in range(depth):
        col=list(words(k))
        fs=[lift(v,f) for f in fields(p,v)]
        for w in col:
            for i in range(2):
                a=w+str(i)
                val=[f.j[w] if isinstance(f,Jet) else f for f in fs[i]]
                for j in range(5): v[j].j[a]=val[j]
        if k==0:
            entries={str(i):[f.j[''] if isinstance(f,Jet) else f for f in fs[i]] for i in range(2)}
        else:
            for w in col:
                for i in range(2):
                    entries[w+str(i)]=[f.j[w] if isinstance(f,Jet) else f for f in fs[i]]
        Jet.span.extend(list(words(k+1)))
        for w in words(k+1):
            if k>0 and not w.endswith('01'):continue
            yield w,[sum(s*entries[z][j] for z,s in expand(w)) for j in range(16)]
WITNESS=['0','1','01','001','101','0001','0101','1101','00001','00101',
         '01101','10001','10101','11101','000001']
def bareiss(a):
    b=[row[:] for row in a]
    n=len(b)
    assert all(len(row)==n for row in b)
    denom=sign=1
    for j in range(n-1):
        if not b[j][j]:
            i=next((i for i in range(j+1,n) if b[i][j]),None)
            if i is None:return 0
            b[j],b[i]=b[i],b[j]
            sign=-sign
        for i in range(j+1,n):
            for k in range(j+1,n):
                v=b[j][j]*b[i][k]-b[i][j]*b[j][k]
                b[i][k],r=divmod(v,denom)
                assert r==0
        denom=b[j][j]
    return sign*b[-1][-1]
def determinant(p):
    r=dict(rows(p,[1,2,3,5,4],6))
    return bareiss([r[w][:4]+r[w][5:] for w in WITNESS])

def certify():
    from math import factorial
    x=[1,2,3,5,4]
    cols=dict(rows(1,x,3))
    base=bareiss([cols[w][:4] for w in WITNESS[:4]])
    assert base==-776728092
    print("two readouts, no hidden node",base)
    degree=2*sum(map(len,WITNESS))
    assert degree==116
    vals=[determinant(p) for p in range(1,degree+2)]
    diffs=[]
    basis=[1]
    poly=[0]*(degree+1)
    for j in range(degree+1):
        diffs.append(vals[0])
        q,r=divmod(vals[0],factorial(j))
        assert not r
        for i,b in enumerate(basis):poly[i]+=b*q
        vals=[b-a for a,b in zip(vals,vals[1:])]
        basis=[a-j*b for a,b in zip([0]+basis,basis+[0])]
    for v in (diffs,poly):
        assert all(x>0 for x in v[:88]) and not any(v[88:])
    for t in (-3,125):
        assert sum(x*t**i for i,x in enumerate(poly))==determinant(1+t)
    print("117 exact determinant samples, positive differences and ordinary shifted coefficients through 87, zero through 116 thereafter")
    print("constant",poly[0])
    print("leading",poly[87])
if __name__=='__main__':
    certify()
