"""Exact local algebra for the disk argument. Python and SymPy."""
import sympy as s
x,y,b,t,Q,P=s.symbols("x y b t Q P", real=True)
A=((1+b*x)**2+b**2*y**2)**2
z=(x+s.I*y+b)/(1+b*(x+s.I*y))
D=s.Matrix([s.re(z),s.im(z)]).jacobian([x,y]).applyfunc(s.factor)
J=s.Matrix([[0,-1],[1,0]])
assert s.factor(A*D.det()-(1-b*b)**2)==0
assert (D*D.T-s.eye(2)*D.det()).applyfunc(s.factor)==s.zeros(2)
assert (D.inv()*J*D.inv().T*(1-b*b)**2-A*J).applyfunc(s.factor)==s.zeros(2)
assert s.degree(A,b)==4
print("Disk Jacobian, conformality, Hamiltonian multiplier and degree 4 verified.")
a=(1+s.I)/2
c=(1-s.I)/2
M=s.Matrix([[a,c],[c,a]])
assert M.det()==s.I and (M.inv()*s.I*J*M.inv().T-J).applyfunc(s.expand)==s.zeros(2)
xx,yy,xy=s.symbols("xx yy xy")
assert s.expand((M.T*s.Matrix([[xx,xy],[xy,yy]])*M)[0,1]-(xx+yy)/2)==0
print("Imaginary-time Hamiltonian sign and mixed derivative verified.")
# Pullback identity on symbolic jets represented by non-affine polynomials.
X=s.Matrix([x+t*x*y+t**2*y**2+t**3*x, y+t*(x*x+y)+t**2*x*y+t**4*y])
B=X.jacobian([x,y])
U=s.Matrix([x**2*y+t*y**2, x+y**3+t*x*y])
def curl(V):
    return V[1].diff(x)-V[0].diff(y)
def compose(V):
    return V.xreplace({x:X[0],y:X[1]})
assert s.expand(curl(B.T*compose(U))-B.det()*compose(curl(U)))==0
V=B.T*X.diff(t)
Xj=[X.applyfunc(lambda z:z.expand().coeff(t,k)) for k in range(5)]
for n in range(1,5):
    Y=Xj[n].jacobian([x,y])
    div=Y.trace()
    rot=n*curl(Xj[n])
    for k in range(1,n):
        div+=s.Matrix.hstack(Xj[k].diff(x),Xj[n-k].diff(y)).det()
        rot+=(n-k)*curl(Xj[k].jacobian([x,y]).T*Xj[n-k])
    assert s.expand(B.det().expand().coeff(t,n)-div)==0
    assert s.expand(curl(V).expand().coeff(t,n-1)-rot)==0
print("Test map: pullback and determinant/curl coefficient recurrences through order 4 verified.")
# Nonuniform parameter sets, test recovery outside their convex hull.
for n in range(1,7):
    d=4*n
    r=s.Rational(1,4)
    nodes=[]
    for j in range(d+1):
        p=s.Rational(2,3)+s.Rational(j,10*d)
        nodes.append((p-r)/(1-p*r))
    length=s.Rational(3,40)
    weights=[s.prod(-v/(u-v) for v in nodes if v!=u) for u in nodes]
    assert all(sum(w*u**k for u,w in zip(nodes,weights))==int(k==0) for k in range(d+1))
    assert sum(map(abs,weights))<= (2*d/length)**d/s.factorial(d)
print("Rational interpolation from positive b to zero verified for degrees 4,8,12,16,20,24.")
