"""Interval part of the pendulum proof. Python 3.12, python-flint 0.9.0.
No external data. All acceptance decisions use Arb enclosures.
"""
from flint import ctx, arb as R
from math import factorial
import sys
ctx.prec = 128

def span(v,w):
    return v.union(w)

def require(b):
    if not b: raise ValueError("undecided")

def cover(test,l,r,depth=0):
    try:
        return test(l,r),depth
    except (ValueError,ZeroDivisionError):
        if depth>=29:
            raise RuntimeError(("not certified",l,r))
        m=(l+r)/2
        a,u=cover(test,l,m,depth+1)
        b,v=cover(test,m,r,depth+1)
        return a+b,max(u,v)

def critical(delta):
    # Positive root of delta*tan(delta*w)=tanh(w).
    lo,hi=R(1)/4,R(3)
    for _ in range(42):
        mid=(lo+hi)/2
        if delta*mid >= R.pi()/2:hi=mid
        elif delta*mid < R.pi()/2 and delta*(delta*mid).tan() < mid.tanh():lo=mid
        else:
            require(delta*mid < R.pi()/2 and delta*(delta*mid).tan()>mid.tanh())
            hi=mid
    require(delta*hi<R.pi()/2 and delta*(delta*lo).tan()<lo.tanh()
            and delta*(delta*hi).tan()>hi.tanh())
    return span(lo,hi)

def finite(al,ar):
    a=span(al,ar)
    k,h=(a-1).sqrt(),(a+1).sqrt()
    dl=((al-1)/(al+1)).sqrt()
    dr=((ar-1)/(ar+1)).sqrt()
    c=a/h*span(critical(dl),critical(dr))
    T=a/k*(1/k).atan()
    M=a/k*(h/k).atan()
    require(1<T and T<c and c<M and M<2*T and 2*c**3>M**3)
    def f(t):return a*(k*t/a).sin()**2-1
    fc,fm=f(c),f(M)
    require(fc>0 and fm>0)
    # q=(M-X)/(M-c), use the factored formula for the cube root.
    def sweep(lo,hi,level):
        q=span(lo,hi)
        X=M-q*(M-c)
        Z=q*(M-c)*(M*M+M*X+X*X)
        if Z.lower()>=0:
            Y=Z.root(3)
        else:
            Y=span(R(0),Z.upper().root(3))
        t=Y+X-c
        if X>1 and (Y<2*T-X or (t>0 and t<c and
                1+(X*X-1)*(f(t)/fc).max(f(t)/fm)<Y*Y)):
            return 1
        # close to q=0 the same monotonicity bound uses 0 <= t <= t.upper()
        if X>1 and t.upper()<c and 1+(X*X-1)*(f(t.upper())/fc).max(f(t.upper())/fm)<Y*Y:
            return 1
        require(level<10)
        mid=(lo+hi)/2
        return sweep(lo,mid,level+1)+sweep(mid,hi,level+1)
    return sweep(R(0),R(1),0)

if __name__=="__main__" and (len(sys.argv)==1 or 'finite' in sys.argv):
    require(2*(R(10)/17).sqrt().asin()**3 > (R.pi()/4+(R(10)/17).asin()/2)**3)
    print("finite cap certified",cover(finite,R(17)/10,R(18)/5),flush=True)

# Functions of s >= 0. Return C(s), S(s), (C-1)/s, (S-1)/s,
# T=(tan(sqrt(s))/sqrt(s)-1)/s in the circular case,
# T=(1-tanh(sqrt(s))/sqrt(s))/s in the hyperbolic case,
# and respectively (T-1/3)/s or (1/3-T)/s.
def coeff(n,off):
    return (R(1)/factorial(2*n+off))
coeffs=[(coeff(j+1,0),coeff(j+1,1),coeff(j+1,0)/3-coeff(j+2,0)+coeff(j+2,1)) for j in reversed(range(16))]
def values(s,circ=False):
    sig=-1 if circ else 1
    if s>2:
        z=s.sqrt()
        C,S=((z.cos(),z.sin()/z) if circ else (z.cosh(),z.sinh()/z))
        require(C>0)
        T=sig*(1-S/C)/s
        return C,S,(C-1)/s,(S-1)/s,T,sig*(R(1)/3-T)/s
    require(abs(s)<3)
    # Power series in sig*s. Each series has tail smaller than 2^-72.
    t=sig*s
    cs=ss=b=R(0)
    for a0,a1,a2 in coeffs:
        cs=cs*t+a0
        ss=ss*t+a1
        b=b*t+a2
    er=R(0,2**-72)
    C,S=1+t*(cs+er),1+t*(ss+er)
    require(C>0)
    B=(b+er)/C
    return C,S,sig*(cs+er),sig*(ss+er),R(1)/3-t*B,B

# Point computations below only choose proposals. Ball tests certify each one.
import math
def proposal(e,Y):
    e=float(e.mid());Y=float(Y.mid())
    d=(1-e)/(1+e)
    if e<1.e-5:e=1.e-5
    d=(1-e)/(1+e)
    r=math.sqrt(e)
    def residual(w):
        z=r*w;y=Y*r
        N=(math.sinh(z)**2-math.sinh(y)**2-(z-y)*math.sinh(2*y))/(z-y)**2
        D=math.atan(math.tanh(z)/math.sqrt(d))/math.sqrt(d)
        return z-y+math.sinh(2*y)/(2*N)-D
    l=1.5;u=2.6
    for i in range(42):
        m=(l+u)/2
        if residual(m)>0:u=m
        else:l=m
    return R(m)

def rootbox(e,Y):
    d=(1-e)/(1+e)
    C,S,C1,S1,_,_=values(4*e*Y**2)
    def gap(W):
        b=W-Y
        _,D,_,D1,_,_=values(e*b*b)
        _,_,_,T,_,_=values(4*e*b*b)
        N1=4*Y**2*C1*D**2+b*b*D1*(D+1)+8*Y*b*S*T
        return Y*(N1-4*Y**2*S1)/(1+e*N1),N1
    def residual(W):
        G,_=gap(W)
        J=W-e*G
        require(J>0 and W>Y and e*d*J**2 < R.pi()**2/4)
        T=values(e*d*J**2,True)[4]
        V=values(e*W**2)[4]
        return -2*W/(1+e)-d*G+d**2*J**3*T+W**3*V
    m=proposal(e,Y)
    step=e.rad()*2+Y.rad()+R(1)/10**7
    for attempt in range(9):
        if residual(m-step)<0 and residual(m+step)>0:
            W=span(m-step,m+step)
            return W,*gap(W)
        step*=2
    raise ValueError('root')

# Monotone functions of a nonnegative squared argument
def limits(s,fn):
    return span(fn(s.lower().max(0)),fn(s.upper()))
def asinC(s):
    return limits(s,lambda x:x.sqrt().asin()/x.sqrt() if x>0 else R(1))
def atanhC(s):
    require(s<1)
    return limits(s,lambda x:x.sqrt().atanh()/x.sqrt() if x>0 else R(1))
def atrem(s,hyper):
    def f(x):
        if not x>R(1)/10**10:return R(1)/3+R(0,1.e-10)
        v=x.sqrt()
        return (v.atanh()/v-1)/x if hyper else (1-v.atan()/v)/x
    if hyper:require(s<1)
    return limits(s,f)
def logC(s):
    return limits(s,lambda x:x.log1p()/x if x>0 else R(1))

def large(el,er,show=False):
    e=span(el,er)
    H,K=(1+e).sqrt(),(1-e).sqrt()
    d=(1-e)/(1+e)
    Y=(R(61)/50)*e*span(el.sqrt(),er.sqrt()) if el>R(1)/13 else R(1)/25
    Wc,_,_=rootbox(e,R(0))
    W,G,N1=rootbox(e,Y)
    D=W-e*G
    require(G>0 and D>0)
    # Find X with X^3 T(e X^2)<G by bisection at endpoints.
    X=R(0);hi=R(2)
    for i in range(17):
        x=(hi+X)/2
        if x**3*values(el*x*x)[4] < G:X=x
        else:hi=x
    require(X>0 and X<W and X**3*values(el*X*X)[4]<G)
    Cx,_,Cx1,_,_,_=values(e*X*X)
    _,Sw,_,Sw1,_,_=values(e*W*W)
    margin=W*(H*X**2*Cx1+1/(1+H)-W**2*Sw1)-G*Cx*H
    if show:print("R",margin)
    require(margin>0)
    Cy,Sy,_,_,_,_=values(e*Y**2)
    E1=(1+(1+e)*N1-Y**2*Sy**2)/((1+e)*(1+e*N1))
    E=1-e*E1
    R1=(1+e)*Y**2*(Sy/Cy)**2*E1
    require(E>0 and E1>0 and e*R1<1)
    C1=(1+1/d)*W**2*Sw**2
    z=(C1-Y**2*Sy**2+Cy**2*R1)/(Cy**2*(1-e*R1))
    _,Sc,_,Sc1,_,_=values(e*Wc**2)
    zc=(1+1/d)*Wc**2*Sc**2
    L=z*logC(e*z)/2
    Lc=zc*logC(e*zc)/2
    require(L>Lc and Lc>0)
    p2=(1-e*e)*z/(2+(1-e)*e*z)
    require(p2>0 and p2<R(10)/3)
    plus=p2/(1+e)*atrem(e*p2/(1+e),True)
    minus=p2/(1-e)*atrem(e*p2/(1-e),False)
    num=(1-e)*plus+(1+e)*minus-2
    den=2+e*((1-e)*plus-(1+e)*minus)
    require(den>0)
    low=-(2*L-Lc)*num.max(0)/den
    t=asinC(e)/K
    if el>R(19)/100:
        s=Y-e*G
        f=atanhC(e*R1)
        require(s>0 and R1>0)
        qlo=2*((D+W-Y)/H+f*(R1*E1).sqrt())
        cup=2*((2*D**3-s**3)/(3*H**3)+f*E**2*R1*R1.sqrt()/(3*E1.sqrt()))
        b=E*(1-e*R1)
        up=(b+(cup-b*qlo).max(0)/(8*t)-1)/e
    else:
        # Rearrange onset mean cost, avoiding division by e.
        Tr=values(e*d*Wc**2,True)[5]
        Hr=values(e*Wc**2)[5]
        deno=2+2*e**2+3*e*Wc**2*((1-e)**2*d*Tr-(1+e)**2*Hr)
        require(deno>0)
        j1=(-2*e-3*Wc**2*((1-e)**2*d*Tr-(1+e)**2*Hr))/deno
        b1=-(Sc**2+Wc**2*Sc1*(Sc+1))/((1+e)*Sc**2)
        up=b1+(j1-b1).max(0)*Wc/(2*H*t)
    if show:print("e",e,"Y",Y,"W",W,"Wc",Wc,"L",L,"Lc",Lc,"q",num/den,"low",low,"up",up)
    require(low>up)
    return 1

if __name__=="__main__" and (len(sys.argv)==1 or 'large' in sys.argv):
    for l,u in [(R(0),R(1)/12),(R(1)/12,R(1)/5),(R(1)/5,R(5)/18)]:
        print("large cap certified",l,u,cover(large,l,u),flush=True)
