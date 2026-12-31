"""Rational bracket in section 4, Fourier moments and floating diagnostics."""
import math as m
from fractions import Fraction as F

def hyper(x):
    p = [sum(x**j / m.factorial(j) for j in range(i,19,2)) for i in (1,0)]
    return [(u,u+F(2,m.factorial(19))) for u in p]

def D(t):
    a = t*F(65,63)
    return a*sum((-t*a)**j/(2*j+1) for j in range(12)), a*(t*a)**12/25

def endpoints(x):
    y = F(1,5)
    (u,U),(c,C) = hyper(x)
    (v,V),_ = hyper(y)
    (l,H),_ = hyper(2*y)
    n = (u*u-V*V-(x-y)*H)/(x-y)**2
    N = (U*U-v*v-(x-y)*l)/(x-y)**2
    assert F(1138,1000) < n < N < F(1140,1000)
    lo = D(u/C)[0]
    # D is increasing as a function of tanh w.
    hi = sum(D(U/c))
    return (x-y+l/(2*N)-hi,x-y+H/(2*n)-lo,hi-u/C,C*C+U*U*F(65,63))

left = endpoints(F(371,1000))
right = endpoints(F(372,1000))
assert left[1] < -F(5,100000) and right[0] > F(8,100000)
assert left[2] < -F(3,1000) and right[3] < F(13,10)
(_,V),(c,_) = hyper(F(1,5))
assert c*c > F(104,100)
r2 = 65*(V/c)**2*(1-F(64,65)*c*c/F(1140,1000))
assert r2 < F(26,100)
assert c*c*(1-r2)/right[3] > F(59,100)
assert F(22,28)+(F(49,40)-1)/2 < F(9,10) and F(49,40)**2 > F(3,2)
assert 25*F(9,10)**3 / 36 < F(59,100)
print('Exact A=64 bracket, cutoff and pulse cost passed')

f = {-2:F(1,8), -1:F(1,2), 1:F(1,2), 2:F(1,8)}
d = {j:j*v for j,v in f.items()}  # derivative coefficients divided by i
assert sum(x*f[-j] for j,x in f.items()) == F(17,32)
assert -sum(x*d[-j] for j,x in d.items()) == F(5,8)
assert -sum(x*y*f.get(-i-j,0) for i,x in d.items() for j,y in d.items()) == F(3,16)
assert 80*F(22,7)*1000 < 260000
print('Exact Fourier moments passed')

def integral(f, a, b, n=1024):
    step = (b-a)/n
    return step/3*m.fsum((1 if i in (0,n) else 2+2*(i%2))*f(a+i*step) for i in range(n+1))

def branch(A,y,check=False):
    h = m.sqrt(1+A)
    k = m.sqrt(A-1)
    d = k/h
    beta = A/(A+1)
    sh,ch,th = m.sinh,m.cosh,m.tanh
    def values(w):
        N = (sh(w)**2-sh(y)**2-(w-y)*sh(2*y))/(w-y)**2
        return N, sh(2*y)/(2*N),m.atan(th(w)/d)/d
    lo,hi = y,y+2/d
    for _ in range(52):
        w = (lo+hi)/2
        N,s,D0 = values(w)
        if w-y+s > D0:
            hi = w
        else:
            lo = w
    B = m.sqrt(beta/N)
    Z = B*m.hypot(ch(w),sh(w)/d)
    e = B*ch(y)
    r = h*th(y)*m.sqrt(1-e**2)
    assert 0 < r < 1
    b = e*m.sqrt(1-r*r)
    t = m.atanh(r)
    def z2(x): return (b*ch(x))**2
    def g(x): return m.sqrt(1-z2(x))
    P = 2*((D0+w-y)/h+integral(g,0,t))
    J = 2*(A**2*(2*D0**3-s**3)/(3*h**3)+integral(lambda x:z2(x)*(z2(x)-b*b)/g(x),0,t))
    if check:
        assert D0 < th(w)
        assert all(m.sqrt(beta*N)*(p-y+s)<sh(p) for p in (y+(w-y)*i/200 for i in range(201)))
        I = integral(lambda x:(k*Z*m.sin(k*x))**2-(A*x)**2,0,D0/h)
        I += integral(lambda x:((h*B*sh(x))**2-(A*(x-y+s)/h)**2)/h,y,w)
        I += integral(lambda x:(z2(x)-b*b)*g(x),0,t)
        assert abs(J-b*b*P-4*I) < 2e-8
    return P,J,b*b

for A,ys in [(16,[.39,.4,.41]),(64,[.2,.24,.28,.3]),(100,[.16,.23,.26]),(400,[.11,.14,.17])]:
    data = [branch(A,y,True) for y in ys]
    for y,(P,J,b2) in zip(ys,data):
        p0,j0,_ = branch(A,y-1.e-6)
        p1,j1,_ = branch(A,y+1.e-6)
        assert abs((j1-j0)/(p1-p0)-b2) < 1.e-6
        assert all(c < J+(t-P)*b2 for t,c,_ in data if t != P)
    print('A',A,len(ys),'branch checks passed (floating point)')
print('Diagnostics only beyond the rational tests')

# Polynomial arithmetic over rationals for the scaled limits in sections 6-7.
def plus(*args):
    out={}
    for p in args:
        for i,v in p.items(): out[i]=out.get(i,0)+v
    return {i:v for i,v in out.items() if v}

def prod(*args):
    out={0:1}
    for q in args:
        out=plus(*({i+j:u*v} for i,u in out.items() for j,v in q.items()))
    return out

def deriv(q):return {i-1:i*x for i,x in q.items() if i}
def anti(q):return {i+1:F(x,i+1) for i,x in q.items()}

e1={1:2,2:2}
w2={1:3,2:3}
err=plus(e1,prod({0:-F(2,3),1:-2},w2),prod({0:F(2,3)},w2,w2))
assert all(i>=3 for i in err)
l={0:5,1:8,2:1}
num=plus(prod({0:1,1:-3},l),prod({1:3,2:3},deriv(l)))
assert num=={0:5,1:17,2:7,3:3} and 14**3 < 216*16
p={1:1}
g=anti(plus(prod(p,p),{0:-1}))
assert g=={3:F(1,3),1:-1}
first=plus(g,prod({0:-2},anti(p),p))
second=plus(prod({0:-1},g),prod({0:-2},{0:3,2:-F(1,2)},p))
assert first=={1:-1,3:F(-2,3)} and second=={1:-5,3:F(2,3)}
assert sum(x*3**(i//2) for i,x in anti(first).items())==-3
print('Exact polynomial checks: onset substitution, ratio monotonicity, two switch derivatives')
