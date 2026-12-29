"""Exact symbolic check via direct expansion of the scalar constraint.
None of the Lyapunov or cubic operator formulas enter this calculation.
x=cos(theta), y=exp(-t), t=log(1+r). Formal support variation eta*P2.
"""
import sympy as sp
x,y,t,c = sp.symbols('x y t c', real=True)
P2 = sp.legendre(2,x)
r1 = sp.expand(P2 - x*sp.diff(P2,x)+(1-x*x)*sp.diff(P2,x,2))
r2 = sp.expand(P2 - x*sp.diff(P2,x))
d = sp.expand(r1+r2)
def lam(l):
    return l*(l+1)
def coeff(v,l):
    poly = sp.Poly(sp.expand(v*sp.legendre(l,x)),x)
    return sp.expand((2*l+1)*sum(a/(i+1) for (i,),a in poly.terms() if i%2==0))
def lap(v):
    return sp.diff((1-x*x)*sp.diff(v,x),x)
def Z(v):
    return -sp.diff((1-x*x)*(r2-r1)*sp.diff(v,x),x)
def dot(v):
    return sp.diff(v,t)-y*sp.diff(v,y)
def solve(source):
    # (2 d_t + 2 - Laplace) w=source, w(0)=0. Keep resonances.
    s=sp.expand(source)
    w=0
    for l in range(sp.degree(s,x)+1):
        a=coeff(s,l)/2
        b=1+lam(l)//2
        for (i,k),val in sp.Poly(a,y,t).terms():
            if b==i:
                z=y**i*t**(k+1)/(k+1)
            else:
                ant=sum((-1)**j * sp.factorial(k)/sp.factorial(k-j)*t**(k-j)/(b-i)**(j+1)
                        for j in range(k+1))
                z=y**i*ant-y**b*ant.subs(t,0)
            w+=val*z*sp.legendre(l,x)
    w=sp.expand(w)
    assert sp.expand(2*dot(w)+2*w-lap(w)-s)==0
    assert sp.expand(w.subs({y:1,t:0}))==0
    return w
def nonlinear(i,j):
    if i==1:
        return sp.Integer(0)
    if i==2:
        return V[1,0]**2 if not j else 2*V[1,0]*V[1,1]
    if not j:
        return 2*V[1,0]*V[2,0]+V[1,0]**3
    return (2*V[1,1]*V[2,0]+2*V[1,0]*V[2,1]+3*V[1,0]**2*V[1,1])
V={(1,0):y+c*x*y**2}
print('principal radius variations',r1,r2)
print('powers of epsilon, eta | ADM coefficient')
for i in (1,2,3):
    for j in (0,1):
        if (i,j)!=(1,0):
            z=nonlinear(i,j)
            source=lap(z)-z
            if j==1:
                source-=y*(d*dot(V[i,0])+Z(V[i,0]+nonlinear(i,0)))
            V[i,j]=solve(source)
        avg=sp.Poly(coeff(V[i,j],0),y)
        assert avg.nth(0)==0 and not avg.nth(1).has(t)
        print(i,j,sp.factor(avg.nth(1)))
assert coeff(V[2,0],0).coeff(y,1)==-sp.Rational(1,2)-c**2/18
assert coeff(V[3,0],0).coeff(y,1)==0
assert coeff(V[3,1],0).coeff(y,1)==2*c**2/375
print('Exact initial data, equations, spherical benchmark and mixed coefficient passed.')
