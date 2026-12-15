import sympy as S
x,y,t,A,B,r,U,V,J,K,Kz,Kt,c=S.symbols("x y t A B r U V J K Kz Kt c")
z=y/(x+y)
H=S.Function("H")(t,z)
Phi=A*x-B*y-t*(x+y)*H*(z-r)**2
def ds(expr):
    return expr.replace(lambda e:e.is_Derivative,lambda e:Kt/t if e.variables==(t,) else Kz).doit().subs(H,K)
f=(r+z)*K+z*(z-r)*Kz
g=(2-r-z)*K+(1-z)*(z-r)*Kz
for v in [ds(Phi.diff(x))-A-t*(z-r)*f,-ds(Phi.diff(y))-B-t*(z-r)*g]:
    assert S.simplify(v)==0
da,db=S.symbols("da db")
ft=ds(Phi.diff(t))+Phi.diff(A)*(da-t+r**2)+Phi.diff(B)*(2-t-(1-r)**2-db)+ds(Phi.diff(r))*r*(1-r)*(U+V)/t
N=t*x+(2-t)*y-x*y/(x+y)
net=K+Kt-1+U*((1-z-2*r)*K+z*(1-z)*Kz)+V*((2-z-2*r)*K+z*(1-z)*Kz)
assert S.factor((x*(da+U*(z-r)*f)+y*(db+V*(z-r)*g)-N-ft)/(x+y)-(z-r)**2*net)==0
q=S.Symbol('q')
assert S.factor(4*(q-1)-(q**4-1)+(q**4-1)**2*(q*q+2*q+3)/(q+1)**2/(q*q+1)**2)==0
print('both potential derivatives, quadratic cancellation and fourth root remainder match')

