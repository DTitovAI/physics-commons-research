"""Exact invariant forms of unscaled [136] center moments. Python 3.9+, SymPy."""
import sympy as s
from itertools import permutations, product
from functools import lru_cache
from math import factorial,comb,prod
A,B,V,R,L,H,T,U,W=s.symbols("A B V R L H T U W")
gens=(A,B,V,R,L,H,T)
orders=((2,0),(0,2),(1,1),(3,0),(2,1),(1,2),(0,3))
def triple(t):return (1,t,-1-t)
def evals(p,q):
    return tuple(sum(x**a*y**b for x,y in zip(p,q)) for a,b in orders)
def basis(d,e,j=0):
    if j==len(gens):
        if d==0 and e==0:yield ()
        return
    a,b=orders[j]
    for n in range(1+max(d,e)):
        if n*a>d or n*b>e:break
        for t in basis(d-n*a,e-n*b,j+1):yield (n,)+t
def mon(x,v):return prod(a**b for a,b in zip(x,v))
@lru_cache(None)
def weights(k,d,j,parity):
    count=(k-d-3*parity)//2
    out={}
    for i in range(count+1):
        for m in range(count-i+1):
            b=(i,m,count-i-m)
            v=tuple(2*z+parity for z in b)
            factor=factorial(k)//(factorial(d)*prod(factorial(z) for z in v))
            for h in product(*(range(y+1) for y in b)):
                if sum(h)!=j:continue
                mul=factor*prod(comb(x,y) for x,y in zip(b,h))
                for a in permutations((1,3,6)):
                    key=(a,h)
                    out[key]=out.get(key,0)+mul*prod((18//x)**y for x,y in zip(a,v))
    return out
def forms():
    result={}
    for k in range(2,10):
        eq=0
        for parity in range(2):
            for c in range((k-3*parity)//2+1):
                d=k-3*parity-2*c
                for j in range(c+1):
                    cols=list(basis(d,j))
                    rhs=[]
                    rows=[]
                    terms=weights(k,d,j,parity)
                    for i,m in product(range(d+1),range(j+1)):
                        p,y=triple(i),triple(m)
                        values=evals(p,y)
                        rows.append([mon(values,v) for v in cols])
                        rhs.append(sum(f*sum(x*x*u for x,u in zip(a,p))**d*mon(y,h)
                                       for (a,h),f in terms.items()))
                    if not cols:
                        assert not any(rhs)
                        continue
                    mat=s.Matrix(rows)
                    sol,free=mat.gauss_jordan_solve(s.Matrix(rhs))
                    sol=sol.xreplace(dict.fromkeys(free,0))
                    assert mat*sol==s.Matrix(rhs)
                    eq+=sum(t*mon(gens,v) for v,t in zip(cols,sol))*U**(c-j)*W**parity
        result[k]=s.expand(eq/6)
    return result
if __name__=='__main__':
    for k,v in forms().items():print(k,v)
