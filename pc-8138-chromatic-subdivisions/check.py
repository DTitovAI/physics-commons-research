from fractions import Fraction as F
from math import factorial
for x,upper in [('1','2.72'),('.5','1.65'),('.55','1.734'),('.33','1.391'),('.3','1.35')]:
    z=F(x)
    assert sum(z**i/factorial(i) for i in range(11))+z**11/factorial(11)/(1-z/12)<F(upper)
assert 1-1/F('2.72')<F(4,5)**2
assert F('.55')*F('1.734')*(F('1.391')-1-F('.06'))+F('1.65')/3*(F('1.35')-F('.2'))<1
for R in range(2,10):
    D=R+1
    h=4 if D==3 else 3 if D<10 else 2
    t=F(1,R**h)
    a=1+R*t
    s=F(4,5)
    y=F(3,10*R)
    d=F(R+1,2*R)*a*((1+y)**D-1-D*(1-s)*y)
    e=t/y*((1+y)**R-1+s)
    sq=(d+e)**2*a**(D-2)
    assert 0<sq<1
    print("D",D,"h",h,"ceiling of 1000*(d+e)^2 =", -((-1000*sq)//1))
# Exhaust all nonempty subgraphs of a doubled triangle at small integral q.
from itertools import combinations, product
for q in (3,4,5):
    edges=[(0,1),(0,1),(0,2),(0,2),(1,2),(1,2)]
    for n in range(1,7):
        for A in combinations(edges,n):
            V=set(sum(A,()))
            if min(sum(i in e for e in A) for i in V)<2:continue
            tau=n if len(V)==2 else sum(a!=b for a,b in combinations(A,2))
            c=n-len(V)+1
            f=0
            for x in product(range(q),repeat=3):
                z=1
                for i,j in A:z*=q*(x[i]==x[j])-1
                f+=z
            assert abs(f)<=q**3*(q-1)**(c-1)*(q-1+tau-1)
print('Exact inequalities and doubled-triangle tests passed.')
