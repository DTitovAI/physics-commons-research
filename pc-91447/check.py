"""Independent quadrature diagnostics. The proof uses no floating-point decision."""
from math import pi, sqrt, asin, cos, sin, tan, sinh, cosh, asinh
A=sqrt(3)/pi
d=.29888839217088918474713047
beta=asin(d/(3*A))
C=A*cos(beta)
l=d*pi/6
D1=1.5*pi*C*C*l/(1+8*l*l/3)
w1=(d+8*D1/3)/9
C1=d/(18*cos(beta))+d*d*tan(beta)/9+C*d/3

def gauss(n):
    result=[]
    for j in range(n):
        x=cos(pi*(j+.75)/(n+.5))
        for step in range(14):
            b,a=0.,1.
            for i in range(1,n+1):
                b,a=a,((2*i-1)*x*a-(i-1)*b)/i
            q=n*(b-x*a)/(1-x*x)
            x-=a/q
        result.append((x,2/(q*q*(1-x*x))))
    return result

def rule(nodes,start,end):
    h=(end-start)/2
    return [(start+h*(1+x),h*w) for x,w in nodes]

def quad(n,cut):
    nodes=gauss(16)
    corr=der=root=0.
    for i in range(2):
        for j in range(n):
            s=pi*(j+.5)/n
            theta=(pi+s)/3
            g=3*asin(sin(theta)/sqrt(3))-pi/2
            gs=cos(theta)/sqrt(3-sin(theta)**2)
            jac=1-3*gs
            alpha=g-beta
            p=tan(alpha)/6
            z=s-3*alpha+i*pi
            vel=6*A*cos(alpha)*sin(g)*jac
            u0=(pi-s)/3
            steps=[cut]+sorted(cut+(t+alpha+i*pi-cut)%(2*pi)
                         for t in [u0,3*u0,u0+2*pi/3,u0+4*pi/3])+[cut+2*pi]
            path=M=J=0.
            for a,b in zip(steps,steps[1:]):
                m=(a+b)/2
                u=1 if cos(m-alpha)+cos(2*m+z+alpha)>0 else -1
                def V(t):
                    return path+d*(t-a)+u*(2*cos(a)-2*cos(t)+cos(2*t+z)-cos(2*a+z))
                for t,r in rule(nodes,a,b):
                    y=2*t+z
                    v0=d+2*u*(sin(t)-sin(y))
                    j0=(u*2*(cos(t)+cos(y))/3-C)/2
                    v1=u*(sin(t)*v0-d*sin(y))
                    j1=u*sin(t)*j0+(u*(w1*cos(t)+(d/3-2*w1)*cos(y))-C1)/2
                    M+=r*(j1+p*v1-u*V(t)*(sin(y)/3+2*p*cos(y)))/pi
                    J+=r*(j0+p*v0)/pi
                path=V(b)
            assert abs(path/pi-vel)<1e-10 and abs(J)<1e-10
            corr-=pi/n*(jac*M/vel+pi*gs*vel/(12*cos(alpha)**2))
            der-=pi/n/(18*C*cos(alpha)**2)
            root+=pi/n*p
    assert abs(root)<1/n**2
    return -corr/der

def exact_test(h):
    k=2+h*d
    def equations(x,e,details=False):
        P=pi*(1+h*e)
        U=(P-pi)/2
        W=(k*P-2*pi)/2
        r=sin(2*x)/sin(2*k*x)
        w=k/(k+r)
        m=2*asinh(sqrt((sinh(h)*cos(x))**2-(cosh(h)*sin(U))**2))
        c=m/(h*P)
        if details:
            a=P/2-x
            loss=(cosh(2*h)-1)*h*c+w*sinh(2*h)**2*(-sin(a)+r*sin(k*a))/sinh(m)
            return [(w-2/3)/h,(c-C)/h,(cos(x)**2-sin(k*x)**2)/h,loss/h**2]
        return (cos(x)**2-sin(k*x)**2-(sin(U)**2-sin(W)**2)/tan_h**2,
               (sin(2*U)+r*sin(2*W)+h*c*sinh(m)/(w*cosh(h)**2))/h)
    tan_h=sinh(h)/cosh(h)
    x,e=pi/6,-d/3
    for i in range(5):
        a,b=equations(x,e)
        c,f=equations(x+1e-6,e)
        g,j=equations(x,e+1e-6)
        A,B,D,E=(c-a)*1e6,(g-a)*1e6,(f-b)*1e6,(j-b)*1e6
        det=A*E-B*D
        x,e=x+(B*b-E*a)/det,e+(D*a-A*b)/det
    assert max(map(abs,equations(x,e)))<1e-9
    vals=equations(x,e,True)
    targets=[w1,C1,D1,-8*sqrt(3)*D1/(3*pi*C)]
    assert max(abs(x-y) for x,y in zip(vals,targets))<8*h
    assert vals[-1]<0
    print("h %.5f   w1 %.5f   C1 %.5f   D1 %.5f   insertion/h^2 %.5f"%(h,*vals))

for h in [.002,.001,.0005]:
    exact_test(h)
samples=[quad(n,cut) for n,cut in [(120,pi/2),(480,pi/2),(480,.33),(960,2.1)]]
print("Displacement estimates",*[round(x,6) for x in samples])
assert max(samples)-min(samples)<.0003
