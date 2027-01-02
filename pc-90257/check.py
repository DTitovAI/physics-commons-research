"""Local algebra and checks directly at sample locks. No network or data files."""
import sympy as sp
import numpy as np
from scipy.optimize import root


def identities():
    h, r = sp.symbols("h r", real=True, positive=True)
    C = sp.sqrt(1+h*h)
    c = -sp.I*h
    z = 1+sp.I*r*h
    beta = -r*r*C*h
    def real(v):
        return sp.factor(v.as_real_imag()[0])
    def zero(v):
        assert sp.simplify(v) == 0, v
    zero(r + real(r*C**2*z**2/(c-1)) - r*r*(r-2)*h*h)
    cubic = beta/h+r*(2*C**2*sp.I*beta*z-C*c*z**3)/(c-1)+r**2*C**3*z**3/(c-1)**2
    zero(real(cubic.subs(r,2)) + 2*h**2*(12*h*h+7)/C)
    # 2+4, check stationary sums and the two-by-two characteristic polynomial.
    # Coefficient lists omit powers above four.
    def series(*x):
        return list(x)+[0]*(5-len(x))
    def add(*v):
        return [sum(col) for col in zip(*v)]
    def mul(u,v):
        return [sum(u[j]*v[k-j] for j in range(k+1)) for k in range(5)]
    def scale(a,u):
        return [a*k for k in u]
    a = 1+2*sp.I*h
    b = -sp.I*h*(28*h*h+13)/3
    ca = series(1,0,-a*a/2,0,a**4/24-a*b)
    sa = series(0,a,0,b-a**3/6)
    Ctheta = series(1,0,0,0,-2*C*C)
    Stheta = series(0,0,-2*C,0,C*(36*h*h+11)/3)
    S = add(scale(C,Ctheta),scale(c,Stheta))
    D = add(scale(c,Ctheta),scale(-C,Stheta))
    for f in [mul(S,ca),mul(sa,add(ca,scale(2,D)))]:
        for x in f:
            zero(sp.im(x).expand(complex=True))
    avg = mul(D,ca)
    diff = mul(S,sa)
    cos2 = add(mul(ca,ca),scale(-1,mul(sa,sa)))
    tr1 = scale(6,avg)
    tr2 = add(scale(2,cos2),scale(4,avg))
    denom = 6*c-(2+4*c)
    lam = series(6*c)
    for i in range(1,5):
        left = mul(add(lam,scale(-1,tr1)),add(lam,scale(-1,tr2)))
        lam[i] = sp.cancel((24*mul(diff,diff)[i]-left[i])/denom)
    zero(real(lam[2]))
    zero(real(lam[4])+12*h*h*(1+4*h*h)*(13+20*h*h)/(1+h*h))
    print("Symbolic checks: quadratic, critical cubic, 2+4 stationarity and critical quartic passed.")


def lock(m,n,d,y,sign):
    # Solve for all heights and one phase gap at given independent real offsets.
    N=m+n
    y=np.array(y,dtype=float)
    h=np.sinh(d)
    C=np.cosh(d)
    basew=np.r_[y[:m]/C,y[m:]/C+np.pi/2]
    bases=np.r_[np.zeros(m),np.ones(n)*d]
    def coords(v):
        w=basew.copy()
        w[m:]+=v[-1]
        a=v[:m-1]
        b=v[m-1:-1]
        return w,bases+np.r_[a,-a.sum(),b,-b.sum()]
    def residual(v):
        w,s=coords(v)
        return (np.cos(w[None,:]-w[:,None])*np.sinh(s[None,:]-s[:,None])).sum(1)[:-1]
    start=np.r_[h*n/m*y[:m-1]/C,h*m/n*y[m:-1]/C,0.]
    sol=root(residual,start,tol=1.e-12)
    w,s=coords(sol.x)
    # Original four-dimensional real Jacobian, with an oblique height direction.
    pos=s[:,None]*np.array([2.,-1.,2.])/3
    J=np.zeros((4*N,4*N))
    field=np.zeros((N,4))
    I=np.eye(3)
    for i in range(N):
        for j in range(N):
            if i==j:
                continue
            v=pos[j]-pos[i]
            rad=np.linalg.norm(v)
            a=w[j]-w[i]
            c=np.cos(a)
            s1=np.sin(a)
            ch=np.cosh(rad)
            g=np.sinh(rad)/rad if rad>1.e-8 else 1+rad**2/6
            field[i]+=np.r_[s1*ch,c*g*v]
            block=np.zeros((4,4))
            block[0,0]=c*ch
            block[0,1:]=s1*g*v
            block[1:,0]=-s1*g*v
            block[1:,1:]=c*(g*I+(ch-g)*np.outer(v,v)/rad**2) if rad>1.e-8 else c*I
            J[4*i:4*i+4,4*i:4*i+4]-=block
            J[4*i:4*i+4,4*j:4*j+4]+=block
    omega=-field[:,0]
    assert abs(omega.sum())<1.e-9 and abs(field[:,1:]).max()<1.e-9
    ev=np.linalg.eigvals(-J)
    assert (abs(ev)<1.e-8).sum()==6
    critical=ev[np.argmin(abs(ev+1j*N*h))]
    assert critical.real*sign>1.e-9,(m,n,d,critical)
    if sign==1:
        assert ev.real[abs(ev)>1.e-8].min()>1.e-9
    return critical.real/(N*np.tanh(d)**2)


if __name__=='__main__':
    identities()
    count=0
    for d in [0.25,1.,2.5]:
        for m,n,shape,mode in [
                (2,2,[-1,1],2),(2,3,[-1,1],2),(2,4,[-1,1],4),
                (2,5,[-1,1],2),(3,6,[-2,1,1],3),(3,6,[2,-1,-1],3),
                (3,7,[-2,0.5,1.5],2)]:
            t=np.tanh(d)
            r=n/m
            eps=0.004 if mode==2 else 0.012
            V=np.array(shape)*eps
            if mode==2:
                expected=r*r*(r-2)*np.mean(V**2)
            elif mode==3:
                expected=-2*(12*t*t+7*(1-t*t))*np.mean(V**3)
            else:
                expected=-2*(1+3*t*t)*(13+7*t*t)*eps**4
            test=lock(m,n,d,list(V)+[0.]*n,np.sign(expected))
            assert abs(test/expected-1)<0.15,(d,m,n,mode,test/expected)
            count+=1
    print(count,"sample equilibria: residual, 6 symmetry modes, sign and leading-term comparisons passed.")
