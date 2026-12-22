"""Drive the actual gates, including inverse half-steps and both reflecting ends."""
import math,cmath
from random import Random
from math import sin,cos,tan,pi,sqrt,exp
def norm(x):
    return sqrt(sum(abs(a)**2+abs(b)**2 for a,b in x))
def distance(x,y,factor=1):
    return norm([(a-factor*c,b-factor*d) for (a,b),(c,d) in zip(x,y)])
def rotate(x,t):
    return [(a*cos(t)-b*sin(t),a*sin(t)+b*cos(t)) for a,b in x]
def shift(x,inverse=False):
    n=len(x)
    y=[[0j,0j] for _ in x]
    for i,(a,b) in enumerate(x):
        if not inverse:
            if i:y[i-1][0]=a
            else:y[0][1]=a
            if i+1<n:y[i+1][1]=b
            else:y[i][0]=b
        else:
            if i+1<n:y[i+1][0]=a
            else:y[i][1]=a
            if i:y[i-1][1]=b
            else:y[0][0]=b
    return y
def K(x,g):
    return [(a*cmath.exp(1j*p*abs(a)**2),b) for (a,b),p in zip(x,g)]
def chir(x):
    return [(a,-b) for a,b in x]
def test(phi,theta,P,g,sign):
    def F(x):
        return rotate(K(shift(rotate(x,phi)),g),theta)
    def inv(x):
        return rotate(shift(K(rotate(x,-theta),[-p for p in g]),True),-phi)
    def U(x):
        return chir(inv(chir(F(x))))
    r=-1/tan(theta) if sign==1 else tan(theta)
    seed=sqrt(P*(1-(r*tan(phi))**2)/(1+r*r))
    a=[seed]
    for j in range(len(g)-1):
        b=cos(phi)*seed if j==0 else sin(phi)*a[j-1]
        a.append(r*b*cmath.exp(-1j*g[j]*abs(r*b)**2)/cos(phi))
    x=[(t,0j) for t in a]
    assert abs(norm(x)**2-P)<1e-11*(1+P)
    y=F(x)
    bad=sqrt(sum(abs(t[1 if sign==1 else 0])**2 for t in y))/sqrt(P)
    err=distance(U(x),x,sign)/sqrt(P)
    assert bad<1e-10 and err<1e-8
    wrong=distance(chir(F(chir(y))),x,sign)/sqrt(P)
    return bad,err,wrong
def pump(theta,x,d,M,cut):
    y=rotate(x,0)
    v=cmath.exp(1j*theta)
    y=[(v*a,b/v) for a,b in y]
    for j in range(len(y)-int(cut)):
        i=(j+1)%len(y)
        y[j]=(y[j][0],y[j][1]*v)
        y[i]=(y[i][0]/v,y[i][1])
    return [tuple(a*cmath.exp(1j*d[j]*(1-exp(-M[j]*abs(a)**2))) for a in pair)
            for j,pair in enumerate(y)]
def main():
    rr=Random(162213)
    g=[rr.uniform(-15,15) for _ in range(192)]
    errors=[]
    for theta in [0.58,0.81,1.02]:
        for P in [0.01,1,9,20]:
            for sign in [1,-1]:
                errors.append(test(.21,theta,P,g,sign))
    a,b,c=map(max,zip(*errors))
    assert c>.5
    print(len(errors),'drives, worst projected and return errors < 1e-10 and 1e-8')
    print('Replacing the inverse step by the forward step gives an error > 0.5 in at least one test')
    for sign in [1,-1]:
        phi=.22
        critical=phi if sign==1 else pi/2-phi
        rho=-1/tan(critical) if sign==1 else tan(critical)
        assert abs(abs(rho*tan(phi))-1)<1e-12
    # Whole line with periodic closure versus a finite cut for an input at the left end.
    n=10
    d=[rr.uniform(-1.5,1.5) for _ in range(n)]
    M=[rr.uniform(1,100) for _ in range(n)]
    for P in [.01,.05,.5,3,30]:
        q=pi-d[0]*(1-exp(-M[0]*P))
        x=[(sqrt(P),0j)]+[(0j,0j)]*(n-1)
        assert distance(pump(q,x,d,M,True),x,-1)<1e-11
        assert distance(pump(q,x,d,M,False),x,-1)>=sqrt(2*P)-1e-10
        assert distance(pump(q+.1,x,d,M,True),x,-1)>.09*sqrt(P)
    print('Both thresholds and 5 setting-loop returns passed, including closure and angle controls')
    # Loss of the exterior test without changing the linear angle.
    p0=2
    for j in (7,35,72):
        x=[(0j,0j)]*100
        x[j]=(sqrt(p0),0j)
        y=shift(x)
        def beta(p):
            return math.atan(1/sqrt(1+p))*(p-p0)**2/(p*p+p0*p0)
        z=[rotate([(a,b)],beta(abs(a)**2+abs(b)**2))[0] for a,b in y]
        assert sum(abs(b)**2 for a,b in z)<1e-20
        assert abs(beta(0)-pi/4)<1e-12
    print('Three escaping pulses confirmed at power 2 with unchanged derivative at zero')
if __name__=='__main__':
    main()
