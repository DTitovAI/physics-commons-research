"""Rational identities for the six-mode linear test. SymPy 1.14."""
from sympy import Matrix, Rational, cancel, diag, expand, eye, factor, fraction, rem, symbols, together
if not __debug__:
    raise SystemExit("Enable assertions")
r,z,t,x,d = symbols("r z t x d", real=True)
J = Matrix([[0,1],[1,0]])
I = eye(2)

def triangular():
    D = Matrix([[Rational(1,2),r],[0,Rational(1,2)]])
    K = 4*J*D.T*J
    W = (K-D.T*(I-D*D.T).inv()).applyfunc(factor)
    def L(E):
        A = K*E*K.T-2*W*E*W.T-4*E[0,1]*J
        return Matrix([A[0,0], A[0,1], A[1,1]]).applyfunc(factor)
    M = Matrix.hstack(*[L(E) for E in (diag(1,0),J,diag(0,1))])
    assert factor(M.det()-512*(256*r**4+1)/(16*r**2-9)**3) == 0
    print("Triangular determinant, numerator 512*(256*r**4+1)")

def zero_mod(expr,var,poly):
    n,b = fraction(together(expr))
    assert rem(n,poly,var) == 0 and rem(b,poly,var) != 0

def complex_case():
    y = z*z
    aa = 1/(4*(1+y))
    w = t*t
    dd = aa*(1+w*y)
    # k and W divided by a
    k, W = [],[]
    for e in (1,-1):
        v = 1+e*t*z
        vc = 1+e*z/t
        k.append(v/dd)
        W.append(factor(v/dd-vc/(1-aa*v*vc)))
    l = [factor(aa*(i*i-2*j*j)) for i,j in zip(k,W)]
    q = factor(aa*(k[0]*k[1]-2*W[0]*W[1]))
    h = factor(l[0]*l[1]-(l[0]+l[1])/(2*dd))
    L = 3*y*y+5*y+3
    f = w*(y-1)*(y**2-y+1)-y**3+9*y**2+7*y
    j = 2*w*(y**6+18*y**5+18*y**4-18*y**2-18*y-1) -17*y**5+44*y**4+97*y**3+80*y**2+19*y+2
    poly = t**4-t**2+1
    a = y**2+2*y-(2*y+1)*w
    b = y**4+4*y**3-4*y-1+(1-6*y**2-4*y**3)*w
    zero_mod(a+w*(1+w*y)**2,t,poly)
    zero_mod(b-w**2*(1+w*y)**4,t,poly)
    zero_mod(3*L*a*q-4*(1+y)*f,t,poly)
    zero_mod(9*L**2*b*h-64*(1+y)**2*j,t,poly)
    assert f.subs(z,1)==15 and j.subs(z,1)==225
    print("Complex branch, both block identities modulo t**4-t**2+1, f(1)=15, j(1)=225")

def rotation():
    a,b = (x+d)/2,(x-d)/2  # squares
    alpha,beta = 1/d-1/(1-x),1/d+1/(1-x)
    p = factor(1/d-2*(a*alpha**2-b*beta**2))
    q0 = factor(2*(1/d**2-2*alpha*beta))  # q/(sqrt(a)*sqrt(b))
    mod = 3*d*d-x*(1-x)
    zero_mod(a*alpha**2+b*beta**2-1/(1-x)**2,d,mod)
    zero_mod(x/d**2-2/(1-x)**2-(1-3*x)/(1-x)**2,d,mod)
    zero_mod(p-(13*x-3)/(3*d*(1-x)),d,mod)
    zero_mod(q0-2*(5*x-3)/(x*(1-x)**2),d,mod)
    zero_mod(p*(p-1/d)+q0**2*a*b+(3*x-1)*(12*x**2-17*x+3)/(x*(1-x)**4),d,mod)
    print("Rotation, scalar factor (1-3*x) and plane determinant factors (3*x-1)*(12*x**2-17*x+3)")

if __name__=="__main__":
    triangular()
    complex_case()
    rotation()
