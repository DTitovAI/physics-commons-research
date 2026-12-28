"""Independent, nonvalidated diagnostic. No data from the interval solver."""
from math import sqrt

# Cartesian rotating equations. Units are rho for distance, s for time.
# Use the original difference of accelerations without a Hill expansion.
def hit(s, mu, R, n):
    rho = (s*s*mu)**(1/3)
    M = 1 - mu
    def rhs(X, Y, U, V):
        q = (X*X + Y*Y)**(-1.5)
        x, y = 1 + rho*X, rho*Y
        f = (x*x + y*y)**(-1.5)
        ax = 2*s*V + (s*s-q)*X + M*s*s*(1 - f*x)/rho
        ay = -2*s*U + (s*s-q)*Y - M*s*s*f*Y
        return U,V,ax,ay
    def add(p,k,d):
        return tuple(v+d*w for v,w in zip(p,k))
    def advance(p,d):
        a = rhs(*p)
        b = rhs(*add(p,a,d/2))
        c = rhs(*add(p,b,d/2))
        e = rhs(*add(p,c,d))
        return tuple(x + d*(aa+2*bb+2*cc+ee)/6 for x,aa,bb,cc,ee in zip(p,a,b,c,e))
    vy = sqrt(2/R - 1 - 2*s + (s*R)**2*(1 + 2*M/(1 + rho*R)))
    p = R,0.,0.,vy
    d = 1/n
    for _ in range(9*n):
        X,Y,U,V = p
        if X*V - Y*U <= 0 or X*X + Y*Y >= 2.6**2:
            raise ArithmeticError("coarse geometry test failed")
        q = advance(p,d)
        if q[1] <= 0:
            lo, hi = 0., d
            for _ in range(45):
                h = (lo+hi)/2
                m = advance(p,h)
                if m[1] > 0: lo = h
                else: hi = h
            if m[0] >= 0 or m[3] >= 0: raise ArithmeticError("wrong section")
            return -m[2]
        p = q
    raise ArithmeticError("no return")

# Solve for the saddle and the compactified upper endpoint by bisection,
# independently of the polynomial lower certificates.
def limit(mu):
    d=mu**(1/3)
    L,H=0.,1.
    for _ in range(60):
        t=(L+H)*.5
        if -1/t**2+t+(1-mu)*t*(2-d*t)/(1-d*t)**2<0:L=t
        else:H=t
    C=1/t+t*t/2+(1-mu)*t*t/(1-d*t)
    L,H=0.,1.
    for _ in range(60):
        x=(L+H)*.5
        if .5/x**2+x>C:L=x
        else:H=x
    return x

def bracket(x,mu):
    if x<.35:return .9,1.1
    if x<.530:return .70,1.15
    if mu>=.216:return .76,1.15
    if x<.545:return .34,1.35
    if mu>=.064:raise ValueError("unphysical box")
    return .34,.80

if __name__=='__main__':
    count=0
    print("Nonvalidated cross-check in Cartesian coordinates")
    for mu in (1e-9,8e-6,.000125,.001,.003375,.008,.0121505856,.027,.064,.125,.216,.343,.45,.5):
        t=limit(mu)
        for x in [.1,.3,.349999,.35,.45,.529999,.53,.542,.544999,.545,t*(1-1e-7),t]:
            if x>t:continue
            lo,hi=bracket(x,mu)
            for R,sign in ((lo,-1),(hi,1)):
                a,b=(hit(x**3,mu,R,n) for n in (128,256))
                if min(sign*a,sign*b)<=0 or abs(a-b)>3e-6:raise ArithmeticError((mu,x,R,a,b))
                count+=1
        if mu in (8e-6,.0121505856,.5):
            x=t*(1-1e-7)
            lo,hi=bracket(x,mu)
            for _ in range(27):
                middle=(lo+hi)/2
                if hit(x**3,mu,middle,384)<0:lo=middle
                else:hi=middle
            print("mu=%.10g, x=%.8f, estimated R=%.7f"%(mu,x,(lo+hi)/2))
    print("PASS %d signed section returns at two time resolutions"%count)
