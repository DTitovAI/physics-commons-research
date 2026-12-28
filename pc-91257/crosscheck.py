"""Exact algebraic checks of interpolation and of the paths of background laws."""
from fractions import Fraction as Q
from math import factorial,comb
from random import Random

def inverse(a):
    n=len(a)
    b=[[v for v in row]+[Q(i==j) for j in range(n)] for i,row in enumerate(a)]
    for i in range(n):
        j=next(j for j in range(i,n) if b[j][i])
        b[i],b[j]=b[j],b[i]
        b[i]=[x/b[i][i] for x in b[i]]
        for j in range(n):
            if i!=j:
                b[j]=[y-b[j][i]*x for x,y in zip(b[i],b[j])]
    return [row[n:] for row in b]

def stencil(sign):
    nodes=[sign*j for j in range(1,8)]
    table=[[Q(x**i,factorial(i)) for i in range(7)] for x in nodes]
    mat=inverse(table)
    for k,row in enumerate(mat):
        for j in range(7):
            assert sum(row[r]*table[r][j] for r in range(7))==int(k==j)
        # Power on the remainder of degree 7 after division by h^k.
        for h in (Q(1,10),Q(1,307)):
            result=sum(c*(x*h)**7 for c,x in zip(row,nodes))/h**k
            assert result==h**(7-k)*sum(c*x**7 for c,x in zip(row,nodes))
    return max(sum(map(abs,row)) for row in mat)

rng=Random(1502)
def paths(m):
    # Uniform test mesh with a core, using small sizes to check the formulas only.
    b=Q(1,4*m)
    r=[b/2+b*i/(2*(m+1)) for i in range(m+2)]
    grid=8*m*(m+1)
    assert all((v*grid).denominator==1 for v in r)
    a=[Q(rng.randrange(-17,18)) for _ in range(m)]
    rest=-sum(a)
    e=-sum(x*y*y for x,y in zip(a,r))
    a.append((e-rest*r[-1]**2)/(r[-2]**2-r[-1]**2))
    a.append(rest-a[-1])
    length=sum(map(abs,a))
    assert length>0
    a=[x/length for x in a]
    initial=Q(1,10)*(Q(3,5)+Q(2*grid-1,6*grid))
    base=initial+sum(abs(x)*y*y for x,y in zip(a,r))/10
    mass1=(Q(3,5)-base-Q(7,40))*Q(4,3)
    half=Q(7,10)-mass1
    assert min(half,mass1)>Q(1,10)
    for t in [Q(-1),Q(-2,7),Q(0),Q(3,5),Q(1)]:
        mcore=[(abs(x)+t*x)/10 for x in a]
        assert min(mcore)>=0 and sum(mcore)==Q(1,10)
        assert initial+mass1+half/4+sum(x*y*y for x,y in zip(mcore,r))==Q(3,5)
    dist=sum(abs(sum(a[:i]))*(r[i]-r[i-1]) for i in range(1,len(r)))/5
    assert dist>=b/(40*(m+2))

if __name__=="__main__":
    print("One-sided Taylor systems, largest row l1 norms:",stencil(1),stencil(-1))
    for m in range(3,43):
        paths(m)
    print("40/40 rational core vectors and 200/200 uncompensated path checks passed")
    # Weighted norm bounds for the Volterra expansion, e^u <= 1/(1-u).
    s=100
    mass=Q(4,s*s)
    step=Q(2,s)+(1+mass)/(s+1)
    assert 2*step<1
    assert (1+mass)/(1-2*step)-1 < Q(1,4)
    print("Weighted estimate at s=100 checked. No finite-size test of the nonlinear flow.")
