"""Exact rational enclosures and independent small matrix checks. No external packages."""
from fractions import Fraction as F
from math import isqrt, sqrt, sin, cos, acos
from cmath import exp
from math import pi

def root(z):
    den=10**18
    lo=isqrt((z.numerator*den**2)//z.denominator)
    assert F(lo,den)**2<=z<F(lo+1,den)**2
    return F(lo,den),F(lo+1,den)

def budget(d):
    c,C=root(F(1,d))
    a,A=root((1+c)/2)[0],root((1+C)/2)[1]
    v=F(d-2,d-1)
    return 1-C+v*(1-A)**2,1-c+v*(1-a)**2

r,R=root(F(1,2))
assert (1-r)**2<F(86,1000)
assert (1-r)*(1+R)/(r-(1-r)/2)<F(9,10)
assert F(1,135)>F(86,1000)**2
assert (1-F(1086,4000))**2>F(1,2)
a=F(2,3)
gamma=1-F(1,405)
den=a-F(1,405)
v=F(5,9)-a*gamma+F(1,3)
coeff=2*(1+root(F(1,135))[1])**2*(1/(9*den)+v)
assert coeff<F(93,100)

def endpoint(V):
    return F(10,9)+F(134,135*9)-V/(9*den)-max(0,F(5,9)-a*a*gamma/(a+V/3))

assert endpoint(F(54,100))>F(1099,1000)
assert endpoint(F(65,100))>F(1059,1000)
for peak,cap,c in [(64,54,45),(77,65,86)]:
    p=F(peak,100)
    assert p*p+(1-p)**2<F(cap,100)
    assert root(1-p)[1]+root(F(2))[1]*F(c,1000)<a
    assert 2-p>F(1086,1000)
assert 1+2*F(86,1000)<2*F(64,100)
print('Rational checks: dual coefficient <',float(coeff)+1.e-12)
print('Endpoint lower bounds at V=.54,.65:',float(endpoint(F(54,100))),float(endpoint(F(65,100))))
B=61*F(7,1000)
g,G=budget(61)
assert F('0.01529385')<g/61<G/61<F('0.01529386')
gap=root(g)[0]-root(B)[1]
assert 0<gap<1
p=(1-gap*gap/4)**2
upper=1+p*p+(1-p)**2
bell=2*(1-2*F(7,1000))**2
assert p>F(1,2) and upper<F('1.90823')<bell==F('1.944392')
print('d=61 cap 0.007: separable < 1.90823, Bell >= 1.944392')
for d in (3,4,19,61,140,1000,1000000):
    lo,hi=budget(d)
    assert hi-lo<F(1,10**15)
    assert lo>1-root(F(1,d))[0]
    print('d=%d onset ~ %.12g'%(d,float(lo/d)))

# Direct complex Fourier-basis check of matching probabilities and calibration.
def ip(a,b):
    return sum(x.conjugate()*y for x,y in zip(a,b))

def combine(A,x):
    return [sum(a*b for a,b in zip(row,x)) for row in zip(*A)]

def verify(d):
    N=d-1
    X=[[float(i==j) for i in range(d)] for j in range(d)]
    Z=[[exp(2j*pi*i*j/d)/sqrt(d) for i in range(d)] for j in range(d)]
    state=[(x+z)/sqrt(2+2/sqrt(d)) for x,z in zip(X[0],Z[0])]
    theta=acos(sqrt((1+1/sqrt(d))/2))
    for fraction in (0,.625,.999,1.0):
        q=fraction*theta
        T=[[cos(q)]+[sin(q)/sqrt(N)]*N]
        for j in range(1,d):
            T.append([-sin(q)/sqrt(N)]+[float(i==j)-(1-cos(q))/N for i in range(1,d)])
        for basis in (X,Z):
            E=[combine(basis,u) for u in T]
            assert max(abs(ip(E[i],E[j])-int(i==j)) for i in range(d) for j in range(d))<2.e-12
            probs=[abs(ip(v,state))**2 for v in E]
            loss=d-sum(abs(ip(v,w))**2 for v,w in zip(E,basis))
            assert abs(loss-(2*sin(q)**2+(1-1/N)*(1-cos(q))**2))<2.e-11
            assert abs(sum(b*b for b in probs)-(cos(theta-q)**4+sin(theta-q)**4/N))<2.e-11
            if fraction==1:
                assert abs(loss-float(budget(d)[0]))<2.e-11 and abs(probs[0]-1)<2.e-12
for d in (3,4,5,7,19,61):
    verify(d)
print('Direct Fourier constructions checked at four angles in six dimensions.')
