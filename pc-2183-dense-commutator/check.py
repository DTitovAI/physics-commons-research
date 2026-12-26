"""Exact finite-stage tests of the interpolation. Python 3, no packages.
There is no finite-dimensional CCR claim. Real data are a subset of the complex test.
"""
from fractions import Fraction as F
assert __debug__

def add(*vectors): return [sum(v) for v in zip(*vectors)]
def scale(c,x): return [c*a for a in x]
def dot(x,y): return sum(a*b for a,b in zip(x,y))

def solve(M,b):
    rows=[list(map(F,r))+[F(c)] for r,c in zip(M,b)]
    n=len(rows)
    for i in range(n):
        j=next((j for j in range(i,n) if rows[j][i]),None)
        if j is None: raise ValueError('dependent')
        rows[i],rows[j]=rows[j],rows[i]
        rows[i]=scale(1/rows[i][i],rows[i])
        for j in range(n):
            if i!=j:
                rows[j]=add(rows[j],scale(-rows[j][i],rows[i]))
    return [r[-1] for r in rows]

def combination(v,c): return add(*(scale(k,w) for k,w in zip(c,v)))
def gram(v): return [[dot(x,y) for y in v] for x in v]
def dual(v,b): return combination(v,solve(gram(v),b))

def experiment(E):
    n=len(E)
    unit=[[F(i==j) for i in range(n)] for j in range(n)]
    H=lambda x:[v*t for v,t in zip(E,x)]
    domain=[]
    image=[]
    pairs=[]
    def verify():
        assert all(dot(u,y)+dot(x,v)==0 for x,u in zip(domain,image)
                   for y,v in zip(domain,image))
        for i in pairs:
            assert domain[i+1]==H(domain[i])
            assert add(H(image[i]),scale(-1,image[i+1]))==domain[i]
    def canonical(f):
        basis=[]; rhs=[]
        for j,(x,y) in enumerate(zip(domain,image)):
            if j-1 not in pairs:
                basis.append(x); rhs.append(-dot(f,y))
            basis.append(H(x)); rhs.append(dot(f,x)-dot(H(f),y))
        basis.extend([f,H(f),H(H(f))])
        rhs.extend([0,dot(f,f)/2,dot(f,H(f))])
        g=dual(basis,rhs)
        pairs.append(len(domain))
        domain.extend([f,H(f)])
        image.extend([g,add(H(g),scale(-1,f))])
        verify()
    def auxiliary(sign,v,perturb):
        # S x = A P x - A* (I-P)x, A defined only on the current domain.
        inv_gram=gram(domain)
        def S(x):
            coeff=solve(inv_gram,[dot(d,x) for d in domain])
            rest=add(x,scale(-1,combination(domain,coeff)))
            return add(combination(image,coeff),dual(domain,[-dot(y,rest) for y in image]))
        cols=[add(x,scale(sign,S(x))) for x in unit]
        w=solve(zip(*cols),v)
        assert add(w,scale(sign,S(w)))==v
        y=add(w,perturb)
        val=S(y)
        domain.append(y); image.append(val)
        err=add(y,scale(sign,val),scale(-1,v))
        assert dot(err,err)<F(1,1000)
        verify()
    canonical(add(*unit[:3]))
    auxiliary(1,unit[0],scale(F(1,100),add(*unit[3:5])))
    canonical(add(unit[0],unit[3],*unit[6:9]))
    auxiliary(-1,unit[4],scale(F(1,100),add(*unit[9:11])))
    canonical(add(unit[1],unit[7],unit[9],*unit[12:15]))
    print("verified",len(domain),"domain vectors,",len(pairs),"canonical pairs, both shifted ranges")

experiment([-1,0,2]*5)
experiment([F(1,j) for j in range(1,16)])
experiment([j*j for j in range(15)])
f=[F(1),F(2),F(3)]
# Dropping a distinct level causes an actual rank loss.
try:
    solve(gram([f,[0,2,3],[0,2,3]]),[0,7,13])
except ValueError:
    pass
else:
    raise AssertionError
assert dot(f,[0,2,3])!=dot(f,f)/2
print("PASS: finite skew interpolation and two-level obstruction")
