"""Exact local tests for PC-91511. These are diagnostics, not the existence proof."""
from fractions import Fraction as F
from itertools import product

# Jets are lists [value, first derivative, second derivative].
def add(x,y): return [a+b for a,b in zip(x,y)]
def scale(t,x): return [t*a for a in x]
def sub(x,y): return add(x,scale(-1,y))
def mul(x,y):
    a,b,c=x
    d,e,f=y
    return [a*d,b*d+a*e,c*d+2*b*e+a*f]
def dot(x,y):return add(mul(x[0],y[0]),mul(x[1],y[1]))
def cross(x,y):return sub(mul(x[0],y[1]),mul(x[1],y[0]))
def minus(x,y):return [sub(a,b) for a,b in zip(x,y)]
def reflect(x,t):
    a=scale(2,dot(x,t))
    return minus([mul(a,u) for u in t],x)
def det(x,y,z):
    return sum(x[j]*(y[(j+1)%3]*z[(j+2)%3]-z[(j+1)%3]*y[(j+2)%3]) for j in range(3))
def line(x,v):return det(*v,cross(x,v))

def circle(t):return (1-t*t)/(1+t*t),2*t/(1+t*t)
def frame(X,c,h,k,kp,u=F(1),w=F(0)):
    # A Taylor expansion at (X,0) with T=(c,h), ds/dt=u and d2s/dt2=w.
    x=[[p,a*u,a*w+b*k*u*u] for p,a,b in [(X,c,-h),(0,h,c)]]
    T=[[a,b*k*u,b*(k*w+kp*u*u)-a*k*k*u*u] for a,b in [(c,-h),(h,c)]]
    return x,T

def run():
    cases=0
    infinity=0
    directions=[circle(t) for t in (F(1,4),F(1),F(3,2))]
    curvatures=[(F(0),F(0)),(F(1,3),F(-7,8)),(F(3),F(0)),(F(2,5),F(2,3))]
    for (ca,ha),(cb,hb),(ka,pa),(kb,pb),L in product(directions,directions,curvatures,curvatures,(F(2,3),F(3))):
        distances=[F(1,3),F(4,5),F(3)]
        if ka:
            distances.append(ha/(2*ka))
        for d in distances:
            # The incident vector is obtained from the fixed source. The
            # outgoing central direction is (1,0). Common scaling is harmless.
            A,TA=frame(F(0),ca,-ha,ka,pa)
            v0=reflect([[F(1),0,0],[F(0),0,0]],TA)
            O=[[-d*j[0],0,0] for j in v0]
            inc=[scale(1/d,j) for j in minus(A,O)]
            va=reflect(inc,TA)
            assert line(A,va)==2*(-ha*pa+3*ka*ca*(ka-ha/d))
            # Solve (B-A) cross va = 0 coefficient by coefficient for B.
            def hit(u,w):
                B,TB=frame(L,cb,hb,kb,pb,u,w)
                return cross(minus(B,A),va),B,TB
            b=hit(0,0)[0][1]/hb
            b2=hit(b,0)[0][2]/hb
            eq,B,TB=hit(b,b2)
            assert eq==[0,0,0]
            assert b==((2*ka-ha/d)*L-ha)/hb
            vb=reflect(va,TB)
            G=(-pb+3*kb*cb*(kb/hb-1/L))*b**3
            G-=3*kb*cb*ha*b*b/(L*hb)
            G+=3*ka*ca*b/L
            G+=(-ha*pa+3*ka*ca*(ha/L-ka))/hb
            assert line(B,vb)==2*hb*G
            cases+=1
            infinity+=int(2*ka*d==ha)
    print('line determinants from reflected Cartesian jets at two hits',cases)
    print('including zero first angular velocity',infinity)

def check_grazing():
    # t and sqrt(1-t^2) are rational via the unit circle.
    for j in range(-30,31):
        r,t=circle(F(j,32))
        a,d=t/r,1/r
        x=[a,1,0]
        ds=[d,t,r**3]
        v=add(x,scale(3,ds))
        m=add(x,scale(4,ds))
        c=sub(scale(F(1,2),mul(v,v)),mul(m,v))
        assert m[1]*c[2]-m[2]*c[1]==-12*t*(1+4*t+5*t*t)
    print('grazing determinant identities',61)

def check_fold():
    count=0
    for i,j in product(range(-12,13),repeat=2):
        a,w=F(i,5),F(j,13)
        A=a*w
        Ad=w*w-a*a+2*A*A
        # Direct derivatives via p,t,R at R=1.
        p=1/((1+w)*(1+a*a))
        t=a*p
        ps,ts,Rs=t,1-p,3*A
        ad=(ts*p-ps*t)/p**2
        wd=(ps+p*Rs)/(p*p+t*t)-2*p*(p*ps+t*ts)/(p*p+t*t)**2
        assert ad==(1+a*a)*w and wd==a*(w*w-1)
        assert Ad-ad*w-a*wd==0
        count+=1
    print('double-root reconstructions',count)
    # Support p=1+eps cos(3 theta), R=1-8 eps cos(3 theta).
    # At six axial hits, F/sin(3 theta) has the following nonzero limit.
    eps=F(1,40)
    for i in range(6):
        q=(-1)**i
        assert 1-8*eps*q>0
        assert 8*eps/(1-8*eps*q)-27*eps**2*q/(1+eps*q)**2>0
    print('simple first-order inflections for a threefold oval, at least',6)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('run with assertions enabled')
    run()
    check_grazing()
    check_fold()
