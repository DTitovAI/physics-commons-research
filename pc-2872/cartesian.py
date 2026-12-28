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
        if X*V - Y*U <= 0 or X*X + Y*Y >= 1.45**2:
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

def roots(s,mu,n):
    cuts = [.68,.85,1.08,1.23]
    for i in range(3):
        a,b = cuts[i:i+2]
        sign = (-1)**i
        for _ in range(31):
            c = (a+b)/2
            if sign*hit(s,mu,c,n)>0: b = c
            else: a = c
        yield (a+b)/2

if __name__ == '__main__':
    total, diff = 0, 0.
    for mu in (1e-10,1e-6,8e-6):
        for s in (.001,.04,.12,.15,.16,.16025,.1605,.17,.18):
            for R,sign,active in ((.68,-1,s<=.1605),(1.23,1,s<=.1605),
                                  (.85,1,s>=.16),(1.08,-1,s>=.16)):
                if not active: continue
                a,b = (hit(s,mu,R,n) for n in (128,256))
                if min(sign*a,sign*b) <= 0 or abs(a-b) >= 1e-7:
                    raise ArithmeticError((s,mu,R,a,b))
                total += 1
                diff = max(diff,abs(a-b))
    print("Nonvalidated Cartesian checks:",total,"signs. Step-halving change < 1e-7")
    for n in (128,256):
        print("s = 0.16025, mu = 0.000008, n =",n,"approximate R:",
              *(f"{r:.7f}" for r in roots(.16025,8e-6,n)))
