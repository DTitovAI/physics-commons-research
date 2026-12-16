"""Finite falsification tests. These never substitute for the infinite-lattice arguments."""
from itertools import product, permutations
from fractions import Fraction

def cross(last):
    a = [0, 1, 2, 3, last]
    q = {Fraction((w-y)*(x-z), (w-z)*(x-y)) for w,x,y,z in permutations(a,4)}
    return sorted(v for v in q if 1 < v <= 2)

def mul(a,b,n):
    # quotient by UV=U^2=0 and V*(y^d-1)=0, basis 1,y,...,y^d,U
    d = len(a)-2
    out = [0]*len(a)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if min(i,j)>d: continue
            if max(i,j)>d:
                out[d+1]=(out[d+1]+x*y)%n
            else:
                l,r=divmod(i+j,d)
                out[r]=(out[r]+x*y)%n
                out[d]=(out[d]+l*x*y)%n
                out[0]=(out[0]-l*x*y)%n
    return tuple(out)

def quotient(n,d):
    def e(a): return tuple(int(i==a) for i in range(d+2))
    def add(a,b,c=1):return tuple((x+c*y)%n for x,y in zip(a,b))
    def m(a,b):return mul(a,b,n)
    one,u,y=e(0),e(d+1),e(1)
    v=add(y,one,-1)
    x=add(one,u)
    p=add(m(x,e(d)),one,-1)
    assert m(x,add(one,u,-1))==one
    assert all(not any(m(a,b)) for a,b in permutations([u,v,p],2))
    # Invertible multiplication by y, and all basis vectors reached by x,y.
    assert len({m(y,a) for a in product(range(n),repeat=d+2)})==n**(d+2)
    # Enumerate the plane relation quotient directly in (5), plus c1-c2.
    # Coordinates are delta,p(t) mod (t-1)(t^d-1), with c=p1(1)
    def power(k):
        # t^k in D[t]/((t-1)(t^d-1)), valid also for k negative
        l,r=divmod(k,d)
        v=[0]*(d+1)
        v[r]=1
        v[d]+=l
        v[0]-=l
        return tuple(t%n for t in v)
    def plane(i,a):
        if i==0:return (1,)+add(power(0),power(a),-1)
        if i==1:return (n-1,)+tuple(-j%n for j in power(-d*a))
        return (0,)+power(a)
    zero=(0,)*(d+2)
    for j,k in product(range(-5,6),repeat=2):
        assert add(plane(0,k),add(plane(1,j),plane(2,k-d*j)))==zero
    N=n*d
    b=N+1
    count=0
    for i in range(3):
        for a in range(1,b):
            for k in range(-2,3):
                r=0 if a==N else a
                assert plane(i,b*k+a)==plane(i,b*(k+r))
                count+=1
    assert plane(2,1)!=plane(2,0)
    # Negative control. A scale one larger fails on the height-one residue.
    assert plane(2,b+1)!=plane(2,1)
    print(f"n={n} d={d} |W1|={n**(2*d+4)} b={b} residue tests={count}")

def shear(n):
    # A redundant relation on an unblocked 3-site periodic array.
    # Change of variables P(z,w)=(z+D w,w), D=1+2T.
    def shift(x,k):return x[k:]+x[:k]
    def apply(x,y,c):
        return tuple((a+b+2*d)%n for a,b,d in zip(x,y,shift(y,c)))
    vals=list(product(range(n),repeat=3))
    for u,w in product(vals,repeat=2):
        assert sum(x*y for x,y in zip(u,apply((0,0,0),w,1)))%n == sum(x*y for x,y in zip(w,apply((0,0,0),u,-1)))%n
    print(f"n={n} shear adjoint tests={n**6}")

def main():
    for last in (4,5):
        print("last", last, "ratios", *(str(t) for t in cross(last)))
    assert Fraction(9,8) in cross(4) and Fraction(9,8) not in cross(5)
    for n in (2,3,4,6):
        for d in (1,2,3):
            quotient(n,d)
        shear(n)
    print("PASS")

if __name__=="__main__":
    main()
