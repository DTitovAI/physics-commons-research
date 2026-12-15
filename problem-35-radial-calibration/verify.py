"""Rigorous shooting and global calibration test. Python 3 + python-flint."""
from flint import arb as R, arb_mat as M, arb_series as S, ctx
from math import comb
ctx.prec = 210
ctx.cap = 125
one, zer = R(1), R(0)
unit = R(0,1)
Q = one/4
def check(b):
    if not b:
        raise ArithmeticError("inclusion failed")
def rows(v):
    return [[x] for x in v]
def col(A,j=0):
    return [A[i,j] for i in range(A.nrows())]
def I(n):
    return M([[int(i==j) for j in range(n)] for i in range(n)])
def start(u,D):
    # Weighted power-series contraction, see Section 4. a=u^4 X, d=D W. Analytic series at the singular end.
    n=110
    x,b,w=[one],[one],[one]
    c=4*u**3/3
    for j in range(1,n+1):
        X,B,W=(S(v,j+1) for v in (x,b,w))
        s=S([0,1],j+1)
        d=D*W
        g=(1+s**4*d)**-1
        x.append((16*(X**Q-X)+12/u**4*s**4*((d*g)**2-s**4))[j]/(j+12))
        b.append(12*(2-s**12-g*g-c*s**3*B**Q-B)[j]/(j+12))
        X=S(x,j+1)
        w.append((W*(4*(X**(-3*Q)-1)+3*c*s**3*B**(-3*Q)))[j]/j)
    def val(z):
        v=zer
        for y in reversed(z):
            v=y+v/8
        return v+unit/2**n
    return [u**4*val(x),val(b),D*val(w),u]
def init(u,D,h):
    v=start(u,D)
    J=[]
    # Cauchy second derivative bound on a 0.005 polydisk is 160000.
    e=one/10**15
    for a,b in [(u+e,D),(u,D+e)]:
        w=start(a,b)
        J.append([(j-i)/e+unit*160000*(2*h+e) for i,j in zip(v,w)])
    J[0][-1]=one
    J[1][-1]=zer
    return v,M(J).transpose()

def field(s,x,J=False):
    a,b,d,u=x
    c=4*u**3/3
    t=s**3
    p=s**4
    g=1/(1+p*d)
    A,B=a**Q,b**Q
    v=A/a
    w=B/b
    f=3*c*(v+t*w)-4
    if J:
        return [[(3*c*v-16)/s,0,24*t*d*g**3,48*u**2*A/s],
                [0,(-3*c*t*w-12)/s,24*t*g**3,-48*u**2*t*B/s],
                [-9*c*d*v/(4*a*s),-9*c*d*t*w/(4*b*s),f/s,12*u**2*d*(v+t*w)/s],
                [0,0,0,0]]
    return [(12*c*A-16*a+12*p*((d*g)**2-p))/s,
            12*(2-s**12-g*g-c*t*B-b)/s,d*f/s,0]
def coeff(s,x,k):
    # Ordinary Taylor coefficients, including 1/j!.
    z=[[v] for v in x[:3]]
    for j in range(k):
        f=field(S([s,1],j+1),[S(y,j+1) for y in z]+[x[3]])
        for i,y in enumerate(z):
            y.append(f[i][j]/(j+1))
    return z
def jac(s,x,k):
    # Local flow derivative at time s with initial value I.
    z=coeff(s,x,k-1)
    v=field(S([s,1],k),[S(y,k) for y in z]+[x[3]],True)
    m=[M([[a[i] if isinstance(a,S) else a for a in row] for row in v]) for i in range(k)]
    W=[I(4)]
    for j in range(k):
        W.append(sum((m[l]*W[j-l] for l in range(j+1)),M(4,4))/(j+1))
    return W
def enclosure(s,h,Y):
    T=s.union(s+h)
    w=[R('0.0001')]*3
    for j in range(22):
        box=[x+unit*d for x,d in zip(Y,w)]+[Y[3]]
        if min(a.lower() for a in box)<=0:
            return
        f=field(T,box)
        if all(h*abs(y)<d for y,d in zip(f,w)):
            q=field(T,box,True)
            if all(h*sum(abs(a) for a in row)<one/2 for row in q):
                return T,box
            return
        w=[d if h*abs(y)<d else h*abs(y).upper()*R('1.25') for y,d in zip(f,w)]
def step(s,h,y,J,r,cb):
    Y=[a+unit*r*(abs(J[i,0])+abs(J[i,1])) for i,a in enumerate(y)]
    box=enclosure(s,h,Y)
    if box is None:
        return
    T,Z=box
    k=4
    W=jac(s,Y,k-1)
    # In the remainder, the transition from the start to the
    # unknown Taylor point has every entry bounded by 2.
    Wk=jac(T,Z,k)[k]
    deriv=sum((v*h**j for j,v in enumerate(W)),M(4,4))+Wk*M([[2*unit]*4 for _ in range(4)])*h**k
    # Recenter the solution after each step. Bound the correction
    # by the same local flow Jacobian, including the u component.
    n=18
    p=coeff(s,[a.mid() for a in y],n-1)
    e=coeff(T,Z,n)
    new=[]
    for i,poly in enumerate(p):
        b=e[i][n]
        for v in reversed(poly):
            b=b*h+v
        new.append(b)
    new.append(y[3].mid())
    err=col(deriv*M(rows([unit*a.rad() for a in y])))
    if cb and not cb(T,Z):return
    return [a+b for a,b in zip(new,err)],deriv*J
def integrate(u,D,r,cb=None):
    y,J=init(u,D,r)
    s=one/8
    steps=0
    while s<1:
        h=min(one/256,1-s)
        while True:
            q=step(s,h,y,J,r,cb)
            if q:break
            h/=2
            if h<=one/2**18: raise ArithmeticError(s)
        y,J=q
        s+=h
        steps+=1
    print('steps',steps)
    return y,J
def shoot(cb=None):
    u,D=R('.9396256147808956'),R('.144540324686916')
    r=R('1e-14')
    y,J=integrate(u,D,r,cb)
    B=M([[1,-1,0,0],[0,0,1,0]])
    C=M([[195,0],[-183,256]])/1000
    T=I(2)-C*B*J
    V=C*M(rows([y[0]-y[1],y[2]-1]))
    for i in range(2):
        check(abs(V[i,0])<r/4)
        check(abs(T[i,0])+abs(T[i,1])<one/2)
    print('preconditioned residual',V,'matrix',T,sep='\n')
    L=(4*R.pi()/3).root(3)*(u+unit*r)**4
    print('radial value',L)
    check(R('1.2565571895916')<L<R('1.2565571895919'))
coef=[[1986,2500,1678,1259],[200,2500,1727,1241],[1156,2500,2500,1759],[604,1088,200,200],[786,1005,1376,2488]]
def diff(x):
    return [b-a for a,b in zip(x,x[1:])]
def bern(v,x):
    if x.mid()>one/2:
        x=1-x
        v=v[::-1]
    n=len(v)-1
    b=zer
    for i in range(n+1):
        b+=comb(n,i)*v[0]*x**i
        v=diff(v)
    return b
def cubic(v,z):
    # Horner in z (or its reflection)
    if z.mid()>one/2:
        v=v[::-1]
        z=1-z
    p,q,r,t=v
    return p+z*(3*(q-p)+z*(3*(p-2*q+r)+z*(t-p+3*(q-r))))
def loss(h):
    q=(1+h).root(4)
    return (q*q+2*q+3)/((q+1)**2*(q*q+1)**2)
def angular(S0,box,mode=0):
    # Test the residual divided by (z-r)^2, including its continuous
    # extension at r. Two small-s branches avoid division by s^4.
    aa,b,d,u=box
    X=S0**3
    a=aa*S0**4
    m=d/(1+d*S0**4)
    r=m*S0**4
    U=u**3/(aa.root(4)**3*3)
    V=X*u**3/(b.root(4)**3*3)
    K=[bern(list(row),X)/1000 for row in zip(*coef)]
    Kt=[X*bern(diff(row),X)/1000 for row in zip(*coef)]
    Kz=[6*y for y in diff(K)]
    def test(z):
        k=cubic(K,2*z)
        l=cubic(Kt,2*z)
        j=bern(Kz,2*z)
        f=(r+z)*k+z*(z-r)*j
        g=(2-r-z)*k+(1-z)*(z-r)*j
        db=(z-r)*g/b
        if not 1+db>0:return False
        net=k+l-1+U*((1-z-2*r)*k+z*(1-z)*j)+V*((2-z-2*r)*k+z*(1-z)*j)
        net-=z*V/b*g*g*loss(db)
        if mode==1:
            # z <= 20 r
            w=R(10,10)*m
            f0=(w+m)*k+z*(w-m)*j
            da=S0**4*(w-m)*f0/aa
            if not 1+da>0:return False
            rem=S0**4*f0*f0/aa*loss(da)
        elif mode==2:
            # z >= 20 r
            if not (k>0 and k+z*j>0):return False
            rem=(1+2*one/19)*k+z*j
        else:
            da=(z-r)*f/a
            if not 1+da>0:return False
            rem=f*f/a*loss(da)
            if da>one and f>0:
                q=(1+da).root(4)
                rem=rem.intersection(f/(z-r)*(1-4/((1+q)*(1+q*q))))
        return net-(1-z)*U*rem>one/100
    def split(lo,hi,n):
        z=R(lo+hi,hi-lo)/2
        if test(z):
            return 1
        if n<=0:
            raise OverflowError
        m=(lo+hi)/2
        return split(lo,m,n-1)+split(m,hi,n-1)
    return split(zer,one/2 if mode!=1 else one/1024,19 if mode or S0.mid()<R(".5") else 13)
def main():
    total=[]
    def cb(s,Y):
        try:total.append(angular(s,Y))
        except OverflowError:return False
        return True
    box=[R('.94','0.011')**4*R(1,'.001'),R(1,'.05'),R('.145','.011')*R(1,'.05'),R('.94','0.011')]
    for mode in (1,2):
        total.append(angular(R(1,1)/16,box,mode))
    shoot(cb)
    print('angular boxes',sum(total))
if __name__=="__main__":main()
