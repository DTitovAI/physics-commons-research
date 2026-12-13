"""Rigorous endpoint coefficients, python-flint 0.8.0. See endpoint.md."""
from flint import arb, arb_mat, ctx
ctx.prec=224
N=156
a=[]
w=[]
for j in range(N):
    x,t=arb.legendre_p_root(N,j,weight=True)
    a.append(8*(x+1))
    w.append((8*t).sqrt())
v=arb_mat([[x.airy_ai()*u] for x,u in zip(a,w)])
K=arb_mat(N,N)
B=arb_mat(N,N)
for j in range(N):
    for i in range(j+1):
        z=a[i]+a[j]
        K[i,j]=K[j,i]=w[i]*w[j]*z.airy_ai()
        B[i,j]=B[j,i]=z*z*K[i,j]
def dot(x,y):
    return (x.transpose()*y)[0,0]
def norm(x):
    return sum(t*t for t in x.entries()).sqrt()
def require(q):
    if not q: raise ArithmeticError('inclusion failed')
def center(x):
    return arb_mat([[t.mid()] for t in x.entries()])
def pad(x,r):
    return x+arb(0,arb(r))
u=center(v)
for _ in range(22):
    u=center(K*u)
u=u*(1/norm(u))
rho=dot(u,K*u)
res=norm(K*u-u*rho)
require(rho>arb('.17') and res<arb('1e-17'))
require(norm(K)<arb('.18') and norm(B)<1 and norm(v)<1)
print('N',N,'bits',ctx.prec)
print('Rayleigh quotient',rho.str(24),'residual',res.str(6))
print('HS norms',norm(K).str(12),norm(B).str(12),norm(v).str(12))
h=pad(rho,'1.1e-15')
s=arb(12).root(3)
d=pad(dot(v,u),'3.2e-14')**2/s
J=h*pad(dot(u,B*u),'6.2e-14')/(2*s)
L=h*h
F=L/(1-L)
G=-((arb(7)/2+4*F)*d+2*J)/(1-L)
shift=G*(1-L)**2/d
for name,x,lo,hi in [
    ('cost',F.sqrt(),'0.1775392210','0.1775392212'),
    ('cost squared correction',G,'-0.122040119','-0.122040118'),
    ('time correction',shift,'-3.93406914','-3.93406913')]:
    print(name,x.str(16))
    require(arb(lo)<x and x<arb(hi))
print('Endpoint intervals verified')
