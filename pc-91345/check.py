"""Certify the two-pole branch by ball arithmetic. Run with assertions enabled."""
from flint import arb as R, acb as C, arb_poly as Poly,ctx
def kernels(J,deg,N):
    # Taylor series on each unit of support, variable t = x-i-1/2.
    # A truncation error bound for evaluation on the real segment.
    h=R(1)/2
    x=Poly([0,1])
    def inv(a):return Poly([(-1)**k/a**(k+1) for k in range(deg)])
    def log(a):return Poly([a.log()]+[(-1)**(k+1)/(a**k*k) for k in range(1,deg)])
    def trunc(p):return p.truncate(deg)
    nodes=[R.legendre_p_root(N,i,weight=True) for i in range(N)]
    ts=[t*h for t,w in nodes]
    weights=[w*h for t,w in nodes]
    def int_add(f,i,lo):
        if i not in f:return Poly([])
        p=f[i]
        p0=p.integral()
        p1=(x*p).integral()
        if lo:
            return p1(h)+prev-p1-x*(p0(h)+prev-p0)
        return p1-p1(-h)+prev+(1-x)*(p0-p0(-h)+prev)
    out=[None]
    for j in range(1,J+1):
        new={}
        err=R(0,R(16)**j / R(2)**(deg-1))
        for i in range(j,2*j):
            if j==1: p=inv(1+h)
            elif j==2:
                a=1+h
                if i==2:p=(1-log(a))*inv(i+h)
                else:p=((h-x)*inv(a)-R(2).log()+log(a))*inv(i+h)
            else:
                u=int_add(f,i-2,True)+int_add(f,i-1,False)
                p=trunc(u*inv(i+h))*inv(i-2+h)
            # additive interval also covers the Taylor tail on [-1/2,1/2].
            new[i]=trunc(p)
        f=new
        prev=err
        out.append([[ ((p(t)+err)*w) for t,w in zip(ts,weights)] for p in f.values()])
    return ts,out

from flint import arb_mat
import numpy as np

J,N=10,152
def predict(grid,sgn,h):
    # Non-rigorous guesses only. Every box is rechecked below.
    T=grid
    X=np.array([float(x) for x in xs])
    if sgn<0: v0=np.log(2*T+1)
    else: v0=.5*np.log(2*T+1)
    q=np.pi/h+(.8 if sgn<0 else -.75)/(1+.35*T)
    w=np.array([(-1)**a * float(k) for a,x,k,i in pts])
    jj=np.array([a for a,x,k,i in pts])
    x=X[np.array([i for a,x,k,i in pts])]
    for _ in range(6):
        g=w[None,:]*np.exp((v0[:,None]*jj-T[:,None]*(sgn*(x-h*jj)))-1j*q[:,None]*x)
        d=1-g.sum(1)
        a=-(g*jj).sum(1)
        b=1j*(g*x).sum(1)
        den=a.real*b.imag-a.imag*b.real
        v0-=(d.real*b.imag-d.imag*b.real)/den
        q-=(a.real*d.imag-a.imag*d.real)/den
    return v0,q

def setup():
    global xs,pts,expi
    ctx.prec=220
    ts,f=kernels(J,248,N)
    ctx.prec=92
    xs=[i+R(1)/2+t for i in range(1,2*J) for t in ts]
    pts=[(j,xs[(i-1)*N+a],k,(i-1)*N+a) for j in range(1,J+1) for i in range(j,2*j) for a,k in enumerate(f[j][i-j])]
    expi=[[C(0,-x*k/16).exp() for x in xs] for k in range(321)]

def record(T,sgn,h,v,q):
    assert abs(T)<=64 and v.exp()<130 and 1<q<4
    u=v.exp()
    # moments with and without y=q, plus the signed Fourier weights
    m=[[R(0) for b in range(4)] for j in range(J+1)]
    ez=[C(0,-q*x).exp() for x in xs]
    a=[R(0)]*len(xs)
    tx=[(-sgn*T*(x-1)).exp() for x in xs[:N]]
    # xs[:N] in (1,2)
    weights={(j,i):(j*v-sgn*T*(i-j*h)).exp() for j in range(1,J+1) for i in range(j,2*j)}
    for j,x,k,i in pts:
        g=k*tx[i%N]*weights[j,1+i//N]
        a[i]+=(-1)**j*g
        row=m[j]
        row[0]+=g
        w=g*x
        row[1]+=w
        w*=x
        row[2]+=w
        row[3]+=w*x
    eps=R(0,'1e-24')
    # For j>10 use u times the tilted A-mass <= 6 (checked).
    if T==0: A=R(1)/2
    else:
        if sgn>0:A=(T-1+(-T).exp())/(T*T)
        else:A=(1-(1+T)*(-T).exp())/(T*T)
    assert A*u < 6
    for row in m[1:]:
        for k in range(4):row[k]+=eps
    tail=m[-1][0].abs_upper()/12
    assert tail < R('1e-9')
    V=1-sum(g*z for g,z in zip(a,ez))
    D=sum(g*z*x for g,z,x in zip(a,ez,xs))
    assert abs(V)+tail+abs(eps)<R('2e-9')
    assert D.real-22*tail-abs(eps)>R('1.4')
    return dict(T=T,v=v,q=q,u=u,m=m,tail=tail,weights=a,D=D)

def sample(rows,cap):
    # Real ball products compute real and imaginary parts separately.
    l=arb_mat([r['weights'] for r in rows])
    a=l*arb_mat([[z.real for z in v] for v in expi[:cap+1]]).transpose()
    b=l*arb_mat([[z.imag for z in v] for v in expi[:cap+1]]).transpose()
    for i,r in enumerate(rows):
        r['nodes']=[1-C(a[i,k],b[i,k]) for k in range(cap+1)]

def bounds(b,dp,dv,dq):
    s=[R(0)]*4
    e=e1=ey=R(0)
    for j,(m,x,y,z) in enumerate(b['m']):
        s[0]+=m
        s[1]+=x
        s[2]+=y
        s[3]+=z
        c=j*dv
        a=c*c*m-2*c*dp*x+dp**2*y
        e+=a+dq*dq*y
        e1+=c*c*x-2*c*dp*y+(dp**2+dq**2)*z
        ey+=a
    tail=b['tail']
    for k in range(4):
        s[k]+=22**k*tail
    e+=11**2*(abs(dv)+2*abs(dp)+2*abs(dq))**2*tail
    e1+=22*11**2*(abs(dv)+2*abs(dp)+2*abs(dq))**2*tail
    ey+=11**2*(abs(dv)+2*abs(dp))**2*tail
    return [v.abs_upper() for v in s+[e,e1,ey]]

def verify(l,b,sgn,h,Y):
    T,U=l['T'],b['T']
    dp=sgn*(U-T)
    dv=b['v']-l['v']+h*dp
    assert dv*dp>0
    dq=b['q']-l['q']
    s,x,y,z,e,e1,ey=[a.max(c) for a,c in zip(bounds(l,dp,dv,dq),bounds(b,dp,dv,dq))]
    rad=(e/8+R('2e-9')).upper()
    assert rad < R('0.001'), ('r',T,rad)
    # Enlarge the real strip to make the sign estimate quantitative.
    delta=R(1)/2500 if U>16 else R(1)/250 if U>8 else R(1)/125 if U>4 else R(1)/50
    rad=(rad+delta).upper()
    assert s < 2
    assert rad<R('0.027')
    # weighted moments for real shifts of magnitude rad
    def shifted(k):
        lo,hi=[sum(jrow[k]*(2*j*rad).exp() for j,jrow in enumerate(i['m']))+22**k*i['tail']*(22*rad).exp() for i in [l,b]]
        return lo.max(hi)
    X,B=shifted(1).upper(),shifted(2).upper()
    assert R('1.4')-e1/8-rad*B>1
    qlo=l['q'].min(b['q']).lower()
    qhi=l['q'].max(b['q']).upper()
    # For points within a common short interval about the predicted q,
    # Re D_w>0. Else the nodes suffice.
    win=((R('1.4')-e1/8-rad*B-R('0.1'))/y).lower()
    assert win>rad and s+rad*X<3
    drift=(s*ey).sqrt()/2 + x/32 + rad*X+R('2e-9')+R('0.00004')
    for k in range(Y*16+1):
        t=R(k)/16
        if t-R(1)/32>qhi-win and t+R(1)/32<qlo+win:
            continue
        for c in (l,b):
            assert abs(c['nodes'][k])>drift, ('node',sgn,T,t,drift,abs(c['nodes'][k]),win)
    # Remote y. Use the uniform upper mass and a subdensity deficit.
    w=l['u'].min(b['u']).lower()
    W=l['u'].max(b['u']).upper()
    if T<5:
        if sgn<0:
            # use actual c1 mass at U with smaller amplitude
            loss=b['m'][1][0]*w/b['u']
            tv=2*W*(R(1)/2).max((-T).exp())
        else:
            loss=sum(b['m'][j][0]*(w/b['u'])**j for j in [1,2])
            tv=2*W+W*W
        assert s-loss+tv/Y+rad*X<R("0.99996"),('tv',sgn,T,s-loss+tv/Y+rad*X)
    else:
        def discount(a):
            return (1-a/(a*a+Y*Y).sqrt()-2*(-a).exp())/a
        if sgn<0: loss=w*discount(U)/2
        else: loss=w*discount(U+1)+w*w*discount(U+2)/2
        assert s-loss+rad*X<R("0.99996"),('discount',sgn,T,s,loss,rad*X)
    return True

def central():
    setup()
    start=None
    for sgn in [-1,1]:
        h=2 if sgn<0 else 1
        last=None
        for left,right,step,Y in [(0,5,.125,20),(5,12,.25,4 if sgn<0 else 8),(12,64,.5,4 if sgn<0 else 6)]:
            grid=np.arange(left,right+step/2,step)
            v,q=predict(grid,sgn,h)
            if last:
                v[0],q[0]=last
            if left==0:
                if start is None:start=(v[0],q[0])
                else:v[0],q[0]=start
            last=(v[-1],q[-1])
            rows=[record(R(float(t)),sgn,h,R(float(a)),R(float(y))) for t,a,y in zip(grid,v,q)]
            for a in rows:
                for H,lo,hi in [(4,'1.83','2.82'), (8,'1.69','2.95'),(16,'1.63','3.03'),(64,'1.59','3.11')]:
                    if a['T']==H:
                        assert a['q']<R(lo) if sgn<0 else a['q']>R(hi)
            if right==64:
                r=rows[-1]
                assert (R('1.58')<r['q']<R('1.59') and 126<r['u']<127) if sgn<0 else (R('3.11')<r['q']<R('3.12') and 10<r['u']<R('10.5'))
            assert all(r['T']==R(left)+i*R(step) for i,r in enumerate(rows))
            assert rows[-1]['T']==right
            sample(rows,16*Y)
            radii=[verify(l,b,sgn,h,Y) for l,b in zip(rows,rows[1:])]
            print('sign',sgn,'T',left,right, 'segments',len(radii),'radius < 0.001',flush=True)



# Compactification at 1/sqrt(T)=0.
from math import factorial as fac
from fractions import Fraction as Fr
def series(s,N):
    def divide(v,a):
        u=[]
        for c in v:u.append((c-s*(u[-1] if u else 0))/a)
        return u
    b=divide([Fr(1)]+[Fr(0)]*(N-1),1 if s>0 else 2)
    if s>0:
        c=divide([Fr(1)]+[Fr((-1)**k,k) for k in range(1,N)],2)
    else:
        c=divide([Fr(0)]+[Fr(k-1,k*2**k) for k in range(1,N)],4)
    yield b
    yield c
    for j in (3,4):
        v=[Fr(0)]*N
        for k in range(N-1):
            if s>0:v[k+1]+=c[k]/(k+1)
            if k+2<N:v[k+2]-=s*c[k]/((k+1)*(k+2))
        m=j if s>0 else 2*j
        c=divide(divide(v,m),m-2)
        yield c

def ball(u):return R(0,abs(u).abs_upper())
def errc(u):
    v=ball(u)
    return C(v,v)
def test_far(s):
    N=24
    ctx.prec=100
    D=R(18)/100
    H=R(11)/10
    A,B=R('0.8'),R('0.5')
    # Absolute majorants through the tail
    m=[None,D if s>0 else R('1.03'),R(1) if s>0 else 2*D*D]
    for j in (3,4,5):m.append(m[-1]*(D if s>0 else D*D)/(j*(j-2)))
    def rem(a,k):
        u=4 if s>0 else 9
        return m[5]*H**5*5**a*(u if k else 1)*(u+1 if k==2 else 1)*R('1.05')
    maj=sum(j*m[j]*H**j for j in range(1,5))+rem(1,0)
    second=sum(j*(j-1)*m[j]*H**(j-2) for j in range(2,5))+rem(2,0)
    assert maj<R('2.9')
    tables=[]
    for j,b in enumerate(series(s,N),1):
        a=j if s>0 else 2*j
        tables.append([])
        for k in range(3):
            poly=[]
            for l,f in enumerate(b):
                if not f:continue
                assert 2*(l+1)-a>=0
                coef=R(f.numerator)*fac(l+k)*2**a/(f.denominator*2**(l+1))
                poly.append((l,coef))
            rad=11*fac(N+k)*R(2)**a*D**(2*(N+1)-a)*(R(4)/3)**N/2**(N+1)
            tables[-1].append((poly,errc(rad)))
    ns=0
    def test(d,t):
        nonlocal ns
        ns+=1
        P=C(1,s*t)
        inv=P**-1
        Z=[C(1)]
        powd=[R(1)]
        for _ in range(N+3):Z.append(Z[-1]*inv)
        for i in range(2*N+1):powd.append(d**(i+1))
        M=[]
        for j,row in enumerate(tables,1):
            a=j if s>0 else 2*j
            M.append([sum(c*powd[2*(l+1)-a]*Z[k+1+l] for l,c in poly)+err for k,(poly,err) in enumerate(row)])
        b=M[0][0]
        c=M[1][0]
        if not c.real > -R('.001'):return False
        univ=b.real+2*(c.real*B-abs(c.imag)*H)-sum(j*m[j]*H**(j-1) for j in (3,4))-rem(1,0)-R('.002')
        if not univ>0:return False
        z=C(1)
        for _ in range(6):
            g=sum(row[0].mid()*z**j for j,row in enumerate(M,1))-1
            u=sum(j*row[0].mid()*z**(j-1) for j,row in enumerate(M,1))
            z=(z-g/u).mid()
        g=abs(sum(row[0]*z**j for j,row in enumerate(M,1))-1)+rem(0,0)
        u=abs(sum(j*row[0]*z**(j-1) for j,row in enumerate(M,1)))-rem(1,0)
        if not u>0:return False
        rad=(g/u*R('1.2')).upper()
        if not (z.real-rad>A and abs(z)+rad<H and (u-second*rad)*rad>g):return False
        z+=errc(rad)
        def S(a,k):return sum(j**a*row[k]*z**j for j,row in enumerate(M,1))+errc(rem(a,k))
        den=S(1,0)
        U=S(0,1)/den
        Q=(S(0,2)-2*U*S(1,1)+U*U*S(2,0))/den
        return abs(U)<R('1.6') and Q.real>0 and Q.real<R('1.35')
    def sub(a,b,x,y,depth=0):
        if test(a.union(b),x.union(y)):return
        assert depth<14,(s,a,b,x,y)
        if b-a>y-x:
            c=(a+b)/2
            sub(a,c,x,y,depth+1)
            sub(c,b,x,y,depth+1)
        else:
            c=(x+y)/2
            sub(a,b,x,c,depth+1)
            sub(a,b,c,y,depth+1)
    sub(R(0),D,R(0),R('.16'))
    print('tail',s,ns,'boxes including subdivisions')

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    central()
    print('Enlarged strips and phase brackets passed.')
    test_far(-1)
    test_far(1)
    print('All enclosures passed.')

