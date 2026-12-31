"""Additional checks, independent of search and tree traversal."""
import sympy as S
import numpy as np
from math import comb
from fractions import Fraction as Q
import charts
from check import CHARTS, half, shift, weights

def zero(q):
    assert S.cancel(q)==0

def identities():
    m,g,b,v,t=S.symbols('m g b v t')
    d=1-m*m
    a=g*d
    A,B,C,D,E=g,b,-1-t,-2*m*t,d*t
    I=12*A*E-3*B*D+C**2
    J=72*A*C*E+9*B*C*D-27*A*D**2-27*B**2*E-2*C**3
    x,y,z=1+3*m*b+6*a,27*d*(4*g+b*b),108*g
    zero(I-(1+2*x*t+t*t))
    zero(J-(2+(6*x-y)*t+(6*x-z)*t*t+2*t**3))
    # Cubic substitution, evaluated after translating a root to zero.
    A,B,C,D=S.symbols('A B C D')
    X=D/(4*v)+C/12
    F=A*v**4+B*v**3+C*v**2+D*v
    zero(4*X**3-(C*C-3*B*D)*X/12-(9*B*C*D-27*A*D*D-2*C**3)/432-D**2*F/(16*v**4))
    I,J,i,j,X=S.symbols('I J i j X')
    L=4*I**3-J**2
    l=12*I**2*i-2*J*j
    D=2*I*j-3*J*i
    U,V=-l/(12*L),2*D/L
    P=4*X**3-I*X/12-J/432
    for r,(u,w,H) in enumerate([(U,V,-2*V*X**2+2*U*X+I*V/36),
                                  (-I*V/144,-U,2*U*X**2-I*V*X/72-J*V/864)]):
        zero(X**r*(i*X/12+j/432)-2*(u+w*X)*P-2*P*S.diff(H,X)+H*S.diff(P,X))
    zero(l*l-4*I*D**2-4*L*(9*I*i**2-j**2))
    l2,d1=S.symbols('l2 d1')
    zero(((-l2/(12*L)+l**2/(12*L**2))+U**2-I*V**2/144-U*(d1/D-l/L))*L/D
         -(D*(9*I*i*i-j*j-3*l2)+3*l*d1)/(36*D**2))
    zero(charts.R.LC()+72*charts.z**2)
    print('invariants, cubic substitution, two Picard-Fuchs rows, elimination, leading coefficient OK')

def axis_values(name,u,q,v):
    if name=='mid':return u,Q(1,8)+q*Q(55,64),2*v-1,0,1
    if name=='high':return (1+7*u)/8,(63+q)/64,2*v-1,0,1
    if name=='t0':return u/8,1-q*(u/8)**2,2*v-1,1,u/8
    if name=='t1':return u*q/8,1-(q/8)**2,2*v-1,1,q/8
    if name=='8':a=q/8;s=a*u;w=-s*v
    if name=='4':a=q/8;s=a*u;w=a*v
    if name=='5':a=q/8;s=u;w=1+v
    if name.startswith('3'):
        w=v/4 if name=='32' else v
        s=w*u;a=w*q/(2 if name=='31' else 1)
    if name[0] in '17':
        s=u/(2 if name[1]=='0' else 1)
        h=q/(2 if name[1]=='1' else 1)
        a=s*h*h;w=s*h*v*(-2 if name[0]=='1' else 1)
    if name=='0':s=u;a=s*q*v*v/4;w=-s*v
    if name.startswith('6'):
        s=u/(2 if name=='60' else 1)
        h=v*Q(3,4) if name=='62' else v
        a=s*q*h*h/(2 if name=='61' else 1);w=s*h
    return 1-s,a,w-1+s,0,1

def eval3(A,y,bern=False):
    for h in y:
        d=len(A)-1
        v=[(comb(d,i)*h**i*(1-h)**(d-i) if bern else h**i) for i in range(d+1)]
        A=sum(c*w for c,w in zip(A,v))
    return A

def mapped():
    t=charts.t
    for name in CHARTS:
        A=charts.cell(name)
        C=charts.controls(A)
        for xyz in [(Q(3,5),Q(4,7),Q(2,3)),(Q(1,4),Q(1,3),Q(5,7))]:
            m,a,b,k,h=axis_values(name,*xyz)
            d=1-m*m
            beta=(m*(1+a)+b*(1-a))/d
            I=1+2*(1+3*m*beta+6*a)*t+t*t
            J=2+(6*(1+3*m*beta+6*a)-27*(4*a+d*beta**2))*t+(6*(1+3*m*beta+6*a)-108*a/d)*t*t+2*t**3
            L=4*I**3-J**2
            D=2*I*J.diff(t)-3*J*I.diff(t)
            V=D*(9*I*I.diff(t)**2-J.diff(t)**2-3*L.diff(t,2))+3*L.diff(t)*D.diff(t)
            z=S.Poly(V.subs(t,k+h*t),t)
            for e in [eval3(A,xyz),eval3(C,xyz,True)]:
                f=list(e[:7])
                if name=='0':
                    s=xyz[0]
                    f[0]*=s**2;f[1]*=s
                assert f[6]<0
                for j in range(7):
                    zero(f[j]*z.nth(6)-f[6]*z.nth(j))
    print('34 rational chart points, power and Bernstein evaluations agree up to positive scale')

def substitutions():
    t=S.symbols('t')
    for i in range(7):
        x=np.identity(7,dtype=object)[i]*weights
        def poly(c):return sum(int(v)*comb(6,j)*t**j for j,v in enumerate(c))/60
        L,R=half(6)
        zero(poly(x@L.T)-(2+t)**6*(t/(2+t))**i)
        zero(poly(x@R.T)-(1+2*t)**i)
        for k in [1,-3,8]:
            zero(poly(x@shift(k))-64*(t+S.Rational(k,2))**i)
    print('energy substitutions on the seven monomials OK')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    identities()
    substitutions()
    mapped()
