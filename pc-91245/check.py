"""Integer interval verification of the high-storage comparison. No packages."""
import math
from pathlib import Path

D = 10**12
class I:
    def __init__(self, a, b=None):
        self.a = a
        self.b = a if b is None else b
        assert type(a) is int and type(self.b) is int and a <= self.b
    def __neg__(x): return I(-x.b,-x.a)
    def __add__(x,y):
        if type(y) is int: return I(x.a+D*y,x.b+D*y)
        return I(x.a+y.a,x.b+y.b)
    __radd__ = __add__
    def __sub__(x,y): return x+(-y)
    def __rsub__(x,y): return (-x)+y
    def __mul__(x,y):
        if type(y) is int: return I(x.a*y,x.b*y) if y>=0 else I(x.b*y,x.a*y)
        p=(x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b)
        return I(min(p)//D,-(-max(p)//D))
    __rmul__ = __mul__
    def __truediv__(x,y):
        if type(y) is int:
            assert y>0
            return I(x.a//y,-(-x.b//y))
        return x*y.inv()
    def inv(x):
        assert x.a>0
        return I(D*D//x.b,-(-D*D//x.a))
    def __rtruediv__(x,y): return y*x.inv()
    def __pow__(x,n):
        if n==2:
            a,b=x.a*x.a,x.b*x.b
            return I(0 if x.a<=0<=x.b else min(a,b)//D,-(-max(a,b)//D))
        assert n>0
        return (x**(n-1))*x
    def sqrt(x):
        assert x.b>=0
        return I(math.isqrt(D*max(0,x.a)),math.isqrt(D*x.b)+1)
    def up(x): return I(x.b)
    def mag(x): return I(max(-x.a,x.b))
    def __repr__(x): return '[%.6g,%.6g]'%(x.a/D,x.b/D)

one=I(D)
def arctan(m):
    s=sum((-1)**i*one/((2*i+1)*m**(2*i+1)) for i in range(14))
    return s+I(0,1)
pi=16*arctan(5)-4*arctan(239)
theta=(1/pi).sqrt().sqrt()
a=4*theta**3
b=6*theta**2
def q(n):
    if n==1: return one/4
    if n%2: return I(0)
    return (-1)**(1+n//2)*one/(n*n-1)/pi
def plus(x,y): return x[0]+y[0],x[1]+y[1]
def mul(x,y): return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def sc(v,x): return v*x[0],v*x[1]
def mod(x): return (x[0]**2+x[1]**2).sqrt().up()
def inv(x): return sc(1/(x[0]**2+x[1]**2),(x[0],-x[1]))
def lin(*terms):
    return [sum(v*z[k] for v,z in terms) for k in (0,1)]
def cv(x,y):
    # Exact integer convolution of conjugate-symmetric sequences
    # given by their zero and positive frequency coefficients.
    l,r=len(x)-1,len(y)-1
    X=x+[(a,-b) for a,b in x[:0:-1]]
    Y=y+[(a,-b) for a,b in y[:0:-1]]
    z=[]
    for n in range(l+r+1):
        u=v=0
        for i in range(max(-l,n-r),min(l,n+r)+1):
            a,b=X[i]
            c,d=Y[n-i]
            u+=a*c-b*d
            v+=a*d+b*c
        z.append((u,v))
    return z

M=12
scale=10**8
def powers(x,y):
    assert len(x)==len(y)==M+1 and x[0][1]==y[0][1]==0
    assert all(type(r) is int and type(s) is int for r,s in x+y)
    f={(1,0):x,(0,1):y}
    for k in range(2,5):
        for j in range(k+1):
            f[k-j,j]=cv(x,f[k-1-j,j]) if j<k else cv(y,f[0,k-1])
    return [{(i,j):(I(D*z[n][0])/scale**(i+j),I(D*z[n][1])/scale**(i+j)) if n<len(z) else (I(0),I(0))
             for (i,j),z in f.items()} for n in range(4*M+1)]
def norm(h): return sum(2*v**2 for v in h).sqrt().up()

def err(E,k,r,f,g):
    # Bound on the centered error and then the mean and full norms.
    m=137*one/100
    c=f/m
    div=1-2*E*k
    assert div.a>0
    P=(r+E*k*g*c)/div
    mean=c+g*P/m
    return P,mean,(P**2+mean**2).sqrt().up()

def verify(e,d,t,x,y,debug=False):
    E=e.up()
    T=t.up()
    P=d.up()
    ps=powers(x,y)
    sr=[]; wr=[]; dx=[]; sp=[]; yp=[]; wp=[]; lp=[]
    tail=one/4-1/pi**2
    for n,z in enumerate(ps):
        s=z[1,0]
        w=z[0,1]
        h=lin((1,s),(d,w))
        h2=lin((1,z[2,0]),(2*d,z[1,1]),(d**2,z[0,2]))
        h3=lin((1,z[3,0]),(3*d,z[2,1]),(3*d**2,z[1,2]),(d**3,z[0,3]))
        N=lin((b,z[2,0]),(4*theta*e,z[3,0]),(e**2,z[4,0]))
        U=lin((2*b,z[1,1]),(b*d,z[0,2]),(12*theta*e,z[2,1]),
              (12*theta*e*d,z[1,2]),(4*theta*e*d**2,z[0,3]),
              (4*e**2,z[3,1]),(6*e**2*d,z[2,2]),(4*e**2*d**2,z[1,3]),(e**2*d**3,z[0,4]))
        L=lin((12*theta**2,h),(12*theta*e,h2),(4*e**2,h3))
        F=lin((a,s),(e,N))
        H=lin((a,w),(e,U))
        if n==0:
            fs=F[0].mag()
            fw=H[0].mag()
            sm=theta+e*s[0]
            ym=theta+e*h[0]
            wi=w[0].mag()
            lm=mod(L)
            continue
        sp.append(mod(s));yp.append(mod(h));wp.append(mod(w));lp.append(mod(L))
        v=lin((1,(q(n),I(0))),(-e,F))
        v2=lin((1,v),(-e*d,H))
        tail-=2*q(n)**2
        W=(t*(n*n+1)/(2*n*n),d/n)
        rad=T*(n*n-1)/(2*n*n)
        Z0=(I(0),-one/n)
        r=lin((1,mul(Z0,v)),(-1,s))
        sr.append(mod(r))
        dx.append(n*mod(r))
        r=lin((1,mul(W,v2)),(-1,w),(-e,mul(Z0,H)))
        wr.append(mod(r)+rad*mod(v2))
        if n==1:
            Z=(t*d,-t**2)
            L1=inv(plus((one,I(0)),sc(a*e,Z)))
            L0=inv((one,-a*e))
            D1=mul(mul(W,L1),L0)
            corr=lin((1,mul(U,L1)),(-a*e,mul(D1,N)))[1]
            Dmod=mod(D1)
            Km=mod(L1)
    R=(norm(sr)**2+tail/(4*M+1)**2).sqrt().up()
    Rs=(norm(dx)**2+tail).sqrt().up()
    Q=(norm(wr)**2+tail).sqrt().up()
    sig=386*one/1000
    assert sm.a>=7*D//10 and sm.b+(2*E*sum(sp)).b<=D
    m0=sm.a-(2*E*sum(sp)).b
    assert m0>=0
    k0=1/(1+4*E**2).sqrt()
    sx,sz,su=err(E,k0,R,fs,6*E*(sig+norm(sp)))
    vinf=sz+pi/(3*one).sqrt()*(Rs+4*E*su)
    smargin=E*(2*sum(yp)+vinf)
    assert ym.a-(E*sz).b>=7*D//10 and ym.a-smargin.b>=0 and ym.b+smargin.b<=D, (ym,smargin,sz)
    Wsup=wi+2*sum(wp)
    du=12*Wsup*su
    kw=T/(1+4*E*I(d.a)*T+4*E**2*T**2).sqrt()
    # e times the resolvent norm is increasing in e.
    g=6*E*(sig*T+norm(yp)+sx)
    xx,xz,xu=err(E,kw,Q+4*E*su+E**2*T*du,fw+E*du,g)
    Lr=(norm(lp)**2+lm**2).sqrt().up()
    EU=du+(Lr+12*su+6*P*xu)*xu
    EN=6*(sig+norm(sp)+sz+sx+43*E/100+mod(ps[0][1,0]))*su
    lead=a*(I(d.a)/E+2*a*I(t.a))/(4*(1+(a*E)**2)*(1+2*a*E*P*T+(a*E)**2))
    lower=lead+corr-Km*EU-a*E*Dmod*EN
    if debug: print('s',R,fs,su,'w',Q,fw,xu,'Lr',Lr,'errors',EU,EN,'lead',lead,'corr',corr,'lower',lower)
    return lower.a

# main: only trial generation uses ordinary floating point.
import cmath
def trial(e,d,t):
    r=6*M+1
    q0=[0,.25]+[(0 if n%2 else (-1)**(n//2+1)/math.pi/(n*n-1)) for n in range(2,M+1)]
    E=[[cmath.exp(2j*math.pi*j*k/r) for k in range(M+1)] for j in range(r)]
    def f(x):return [x[0].real+sum(2*(v*b).real for v,b in zip(x[1:],u[1:])) for u in E]
    def g(y):return [sum(v*b.conjugate() for v,b in zip(y,u))/r for u in zip(*E)]
    th=math.pi**(-.25)
    a=4*th**3
    z0=[0]+[-1j/k for k in range(1,M+1)]
    W=[0]+[t*(k*k+1)/(2*k*k)+1j*d/k for k in range(1,M+1)]
    Z=[x+d*y for x,y in zip(z0,W)]
    K0=[x/(1+a*e*x) for x in z0]
    K=[x/(1+a*e*x) for x in Z]
    DW=[w/(1+a*e*x)/(1+a*e*y) for w,x,y in zip(W,z0,Z)]
    s=w=[0]*(M+1)
    for _ in range(14):
        vals=list(zip(f(s),f(w)))
        N=g([p*p*(6*th**2+4*th*e*p+e**2*p*p) for p,v in vals])
        U=g([v*((2*p+d*v)*6*th**2+(3*p*p+3*d*p*v+d*d*v*v)*4*th*e+(4*p**3+6*p*p*d*v+4*p*d*d*v*v+d**3*v**3)*e**2) for p,v in vals])
        F=[x-e*e*y for x,y in zip(q0,N)]
        s=[v*x for v,x in zip(K0,F)]
        w=[v*x-e*e*y*u for v,x,y,u in zip(DW,F,K,U)]
        s[0]=-e*N[0]/a
        w[0]=-e*U[0]/a
    return [[(round(scale*v.real),round(scale*v.imag)) for v in x] for x in (s,w)]

def box(i,j,N):
    p=I(i*D,(i+1)*D)/N
    e=I(j*D,(j+1)*D)/(4*N)
    def fun(p):return (2*p/(1+p**2),(1-p**2)/(1+p**2))
    d=I(fun(I(p.a))[0].a,min(D,fun(I(p.b))[0].b))
    t=I(max(0,fun(I(p.b))[1].a),fun(I(p.a))[1].b)
    v=(i+.5)/N
    x,y=trial((j+.5)/(4*N),2*v/(1+v*v),(1-v*v)/(1+v*v))
    return verify(e,d,t,x,y)

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Assertions are required")
    N=20
    m,i,j=min((box(i,j,N),i,j) for i in range(N) for j in range(N))
    print("degree",M,"boxes",N*N,"smallest lower numerator",m,"over",D,"at cell",i,j)
    assert 10*m>=D
    print("PASS: (J0-J) / (e^2 delta) >= 1/10")
