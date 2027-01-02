"""Direct scalar-optics test. No lensing code or external packages."""
from math import atan2, sqrt, sin, cos
from sys import argv
W=0.1
A,B=0.25,0.65
C=315/(256*W)                 # integral of bump = 1
Z=(0.,0.,1.)
E=(1.,0.,0.)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def add(a,b,t=1.): return tuple(x+t*y for x,y in zip(a,b))
def send(f,u,v):
    # Shortest arc u to v, f tangent at u.
    return add(f,add(u,v),-dot(f,v)/(1.+dot(u,v)))
def trace(lens,tau,axis,h,N):
    u=add((0.,0.,cos(h)),axis,sin(h))
    state=(0.,0.)+u+send(E,Z,u)
    def rhs(q,r):
        x,y,a,b,c,i,j,k=q
        gx=gy=gz=0.
        for z,(l,m,U,V,T) in zip((A,B),lens):
            s=(r-z)/W
            if abs(s)>=1.:continue
            t=1.-s*s
            # log(lapse) = -tau * bump * (linear + quadratic)
            gradx=l+U*x+V*y
            grady=m+V*x+T*y
            w=tau*C*t**4
            gx=w*gradx
            gy=w*grady
            gz=-4.*s*t**3*tau*C/W*(x*(l+gradx)+y*(m+grady))
        g=gx*a+gy*b+gz*c
        f=-(gx*i+gy*j+gz*k)
        return (a/c,b/c,(gx-a*g)/c,(gy-b*g)/c,(gz-c*g)/c,a*f/c,b*f/c,f)
    dz=1./N
    for t in range(4*N//5):
        z=t*dz
        v=rhs(state,z)
        w=rhs(add(state,v,dz/2),z+dz/2)
        y=rhs(add(state,w,dz/2),z+dz/2)
        m=rhs(add(state,y,dz),z+dz)
        state=tuple(q+dz*(a+2*b+2*c+d)/6 for q,a,b,c,d in zip(state,v,w,y,m))
    x=state[:2]+(0.8,)
    u=state[2:5]
    p=state[5:]
    assert max(abs(dot(p,u)),abs(dot(u,u)-1),abs(dot(p,p)-1))<1.e-8
    b=dot(x,u)
    s=add(x,u,sqrt(1-dot(x,x)+b*b)-b)
    y=send(send(p,u,s),s,Z)
    return s,atan2(y[1],y[0])
def both(lens,tau,h,N):
    s,beta=trace(lens,tau,E,0,N)
    def column(v):
        a=trace(lens,tau,v,h,N)[0]
        b=trace(lens,tau,v,-h,N)[0]
        f=tuple((x-y)/(2*h) for x,y in zip(a,b))
        return send(add(f,s,-dot(f,s)),s,Z)
    x,y=column(E),column((0.,1.,0.))
    return beta,atan2(y[0]-x[1],x[0]+y[1])  # inverse polar angle
def limits(lens):
    (x,y,a,b,c),(u,v,d,e,f)=lens
    # cross term and the ordered smooth-lens integral, including slab width
    t=(x*v-y*u)*(1.-B+A)/2
    j=(e*(a-c)+b*(f-d))/2*(A*(1-B)*(B-A)-(1-B+A)*W**2/11)
    return (t,-t-j,j)
def test(lens,t,h,N):
    vals=[both(lens,z,h,N) for z in (t,-t)]
    b,w=[(i+j)/(2*t*t) for i,j in zip(*vals)]
    return (b,w,-b-w)
def extra():
    from fractions import Fraction as Q
    from itertools import product
    # Rational radial curl identity for several lens pairs.
    for a,b,r in [(1,2,5),(2,7,8),(3,5,13)]:
        assert (Q(1,a)-Q(1,b))*(Q(1,b)-Q(1,r))+Q(1,b*b)==(1-Q(b-a,r))/(a*b)
    # A fourth-moment quadrature for an ordered wedge with unequal-shell covariance.
    # Independent centered variables with variance 1 and fourth moment 3.
    nodes=[(-sqrt(3),1/6),(0.,2/3),(sqrt(3),1/6)]
    s=0.
    for vec in product(nodes,repeat=4):
        (a,i),(b,j),(c,k),(d,l)=vec
        e=.6*a+.8*c
        f=-.8*b+.6*d
        s+=i*j*k*l*(a*f-b*e)**2
    # direct pairing 1+1, exchange pairing -2*0.6*(-0.8).
    assert abs(s-2.96)<1e-12
    # A spherical triangle. Measure its signed angle two ways and change
    # the initial screen. Subdivide each edge by its normalized midpoint.
    x=(3/5,0.,4/5)
    y=(0.,5/13,12/13)
    area=2*atan2(dot(Z,cross(x,y)),1+dot(Z,x)+dot(x,y)+dot(y,Z))
    for phase in [0.,.2,-1.3]:
        f=(cos(phase),sin(phase),0.)
        v=f
        for i,j in [(Z,x),(x,y),(y,Z)]:
            m=tuple(a/sqrt(2+2*dot(i,j)) for a in add(i,j))
            v=send(send(v,i,m),m,j)
        assert abs(atan2(dot(Z,cross(f,v)),dot(v,f))-area)<1.e-13
    print('radial identity, unequal-shell Wick example, loop and screen tests PASS')
def main():
    extra()
    N=int(argv[1]) if len(argv)>1 else 800
    assert N>=400 and N%20==0
    print('RK4 steps per unit z',N)
    for lens in [((1,0,0,0,0),(0,1,0,0,0)),((0,0,2,0,-2),(0,0,0,3,0)),
                 ((1,-1,1,1,1),(-1,0,3,2,-1)),((1,0,1,0,-1),(1,0,2,0,-2))]:
        exact=limits(lens)
        print('slabs',lens,'target beta omega Sachs',*(round(k,9) for k in exact))
        for t,h in [(0.004,0.0004),(0.002,0.0002),(0.001,0.0001)]:
            out=test(lens,t,h,N)
            print(' tau',t,'inclination',h,'measured',*(round(k,7) for k in out))
            assert max(abs(x-y) for x,y in zip(out,exact))<12*t*t+4.e-6
    print('PASS')
if __name__=='__main__': main()
