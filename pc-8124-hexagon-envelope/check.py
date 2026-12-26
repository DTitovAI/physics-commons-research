"""Small reproducible tests for the period-six wire. No numerics needed for the proof."""
from math import sin,cos,atan,asin,sqrt,pi,hypot
from fractions import Fraction as F

def geometry(t,A):
    V=A*A*cos(t)**2+sin(t)**2
    B=(1-A*A)*sin(t)*cos(t)
    b=sqrt((A+1)**2*V-A*A)/A
    return (A*b-B)/V,b,(A*b+B)/V

def halfstep(t,A):
    a,b,c=geometry(t,A)
    return t+2*atan(1/a)

def close(x,y,scale=1e-8):
    assert abs(x-y)<=scale*(1+abs(x)+abs(y)),(x,y)

def planar():
    for A in (1.,1.2,3.,8.,64.,1600.):
        for j in range(75):
            t=pi*(j-27)/74
            a,b,c=geometry(t,A)
            f=halfstep(t,A)
            for r,s in zip(geometry(f,A),(b,c,a)):
                close(r,s)
            close(halfstep(halfstep(f,A),A),pi+t)
            m=(f+t)*.5
            close((A+1)*sin((f-t)*.5),hypot(A*cos(m),sin(m)))
            for theta in (t,f):
                assert (A*A*cos(theta)*cos(m)+sin(theta)*sin(m))>0
        end=asin(A/(1+A))
        close(halfstep(end,A),pi/2)
    print('450 planar triples, ellipse support and endpoint checks OK')

def rescaling():
    # Exact pointwise change of basis, using b^2 D to avoid square roots.
    # At arbitrary rational u use arithmetic in Q[b]/(b^2-k).
    class B:
        def __init__(self,x,y=0):
            self.x,self.y=F(x),F(y)
        def __add__(s,t):
            if not isinstance(t,B):t=B(t)
            return B(s.x+t.x,s.y+t.y)
        __radd__=__add__
        def __neg__(s):return B(-s.x,-s.y)
        def __sub__(s,t):return s+(-t)
        def __rsub__(s,t):return (-s)+t
        def __mul__(s,t):
            if not isinstance(t,B):t=B(t)
            return B(s.x*t.x+s.y*t.y*k,s.y*t.x+s.x*t.y)
        __rmul__=__mul__
        def __truediv__(s,t):
            if isinstance(t,B):
                return (s*B(t.x,-t.y))/(t.x*t.x-k*t.y*t.y)
            return B(s.x/F(t),s.y/F(t))
        def __eq__(s,t):return (s.x,s.y)==(t.x,t.y)
    count=0
    for A in map(F,(1,2,13,64,1300,2000)):
        for j in range(11):
            u=F(j,2)
            D=1+u*u
            W=A*A+u*u
            V=W/D
            k=((A+1)**2*V-A*A)/(A*A)
            b=B(0,1)
            a=(A*b+(A*A-1)*u/D)/V
            c=(A*b-(A*A-1)*u/D)/V
            p=(A*c+u)/W
            q=b/A*(1+c/b)*(1+c/b)
            r=A**3*b/(W*W)
            for X,Y in [(1,0),(0,1)]:
                I,J,K=a*X,b*Y,-c*(X+Y)
                w0,w1,w2=(I-J+K)/2,(I+J-K)/2,(J+K-I)/2
                Xdot=(c*w1/b-w0)/D
                Ydot=(a*w2/b-c*w1/b)/D
                assert Xdot+(u/D)*X==p*X+q*A*Y/(2*D)
                assert -A*(Ydot-u*Y/D)/(2*D)==r*X+p*A*Y/(2*D)
                count+=1
    assert F(128,129)**2-F(1,2)>0
    assert (F(128,129)**2-F(1,2))**2 > F(4*4*33,64**2)
    print(count,'exact two-component basis-vector checks and angle constant OK')

def rk(g,end,n,z):
    def plus(x,y,h):return tuple(a+h*b for a,b in zip(x,y))
    h=end/n
    for k in range(n):
        t=k*h
        a=g(t,z)
        b=g(t+h/2,plus(z,a,h/2))
        c=g(t+h/2,plus(z,b,h/2))
        d=g(t+h,plus(z,c,h))
        z=tuple(x+h*(i+2*j+2*l+m)/6 for x,i,j,l,m in zip(z,a,b,c,d))
    return z

def linear(A,n):
    def angular(t,z):
        a,b,c=geometry(t,A)
        i,j,k=a*(z[1]-z[0]),b*(z[2]-z[1]),c*(z[0]-z[2])
        return ((i-j+k)/2,c*(i+j-k)/(2*b),a*(j+k-i)/(2*b))
    def scaled(u,z):
        x,y=z
        D=1+u*u
        W=A*A+u*u
        b=sqrt((A*(A+2)+(2*A+1)*u*u/(A*A))/D)
        c=(A*b*D-(A*A-1)*u)/W
        p=(A*c+u)/W
        q=b/A*(1+c/b)**2
        r=A**3*b/W**2
        return p*x-q*y,r*x-p*y
    u=A/sqrt(2*A+1)
    D=1+u*u
    z=rk(angular,asin(A/(1+A)),n,(0,1,1))
    x,y=rk(scaled,u,n,(1,0))
    H=z[2]-z[0]
    close(H,(x-2*D*y/A)/sqrt(D),1e-7)
    return H

def cross(x,e,y):
    a,b,c=x
    d,f,g=e
    l,m,n=y
    return a*(f*n-g*m)+b*(g*l-d*n)+c*(d*m-f*l)
def halfturn(p):
    a,b,c=p
    return (-a,-b,c)
def ode(A,alpha,t,state):
    end=asin(A/(A+1))
    angle=t*end
    a,b,c=geometry(angle,A)
    fac=[end,end*c/b,end*a/b]
    # Test the local shooting mechanism in the first angle coordinate.
    # Use a finite-smoothness bump directly in angle for this diagnostic.
    # The analytic construction uses a smooth bump in the uniform time.
    h=max(0,1-((t-.94)/.04)**2)
    q=alpha*h**5
    qp=-alpha*10*h**4*(t-.94)/.04**2
    theta=[angle+q,angle+2*atan(1/a),angle+pi-2*atan(1/c)-q]
    fac[0]+=qp
    fac[2]-=qp
    r=state[:3]
    P=[(A*sin(s),cos(s),0) for s in theta]
    W=[(A*cos(s)*r[i]*fac[i],-sin(s)*r[i]*fac[i],0) for i,s in enumerate(theta)]
    Z=[(r[i]*x,r[i]*y,state[3+i]) for i,(x,y,z) in enumerate(P)]
    Z.append(halfturn(Z[0]))
    E=[tuple(y-x for x,y in zip(X,Y)) for X,Y in zip(Z,Z[1:])]
    U=[tuple(x/hypot(*e) for x in e) for e in E]
    U.append(halfturn(U[2]))
    # Reflection fixes radial rates R+K*height_rate.
    # Then velocities are C+L*height_rate.
    R=[];K=[];C=[];L=[]
    for i in range(3):
        dx,dy,dz=(x-y for x,y in zip(U[i-1],U[i]))
        s,u,_=P[i]
        p,t,_=W[i]
        d=dx*s+dy*u
        ri=-(dx*p+dy*t)/d
        ki=-dz/d
        R.append(ri);K.append(ki)
        C.append((p+s*ri,t+u*ri,0))
        L.append((s*ki,u*ki,1))
    C.append(halfturn(C[0]));L.append(halfturn(L[0]))
    # The three determinant equations have form
    # x_i+u_i+(y_i+z_i*u_i)*u_(i+1)=0 for the height rates u.
    vals=[]
    for i,e in enumerate(E):
        f=cross(L[i],e,C[i+1])
        vals.append([cross(C[i],e,C[i+1])/f,cross(C[i],e,L[i+1])/f,cross(L[i],e,L[i+1])/f])
    u=[0.,0.,0.]
    a=[y for x,y,z in vals]
    for _ in range(4):
        g=[-x-z*u[i]*u[(i+1)%3] for i,(x,y,z) in enumerate(vals)]
        v=[(g[i]-a[i]*g[i-2]+a[i]*a[i-2]*g[i-1])/(1+a[0]*a[1]*a[2]) for i in range(3)]
        if max(abs(x-y) for x,y in zip(u,v))<1e-13:
            u=v
            break
        u=v
    assert max(abs(x+u[i]+(y+z*u[i])*u[i-2]) for i,(x,y,z) in enumerate(vals))<1e-8
    return tuple(r+k*h for r,k,h in zip(R,K,u))+tuple(u)
def shoot(A,eps,alpha,n):
    y=rk(lambda t,z:ode(A,alpha,t,z),1.,n,(1.,1.,1.,0.,eps,eps))
    return y[0]-y[2],(y[5]-y[3])/eps

if __name__=='__main__':
    planar()
    rescaling()
    out=[linear(A,4096) for A in (1,1024,1600)]
    close(out[0],-1/sqrt(3))
    assert out[1]<0<out[2]
    print('Exploratory vertical residual at 1, 1024, 1600:',*(round(x,6) for x in out))

    for A,H in zip((1.,1024.,1600.),out):
        eps=1.e-5
        n=800
        h,v=shoot(A,eps,0,n)
        slope=(shoot(A,eps,1.e-7,n)[0]-h)/1.e-7
        assert slope>0
        corrected,V=shoot(A,eps,-h/slope,n)
        assert abs(corrected)<1.e-10 and abs(V-H)<1.e-5
        print('Nonlinear diagnostic, A =',int(A),'scaled vertical residual',round(V,4))
