"""Exact local checks for PC-6472. Python 3 standard library only."""
from fractions import Fraction as Q
from math import factorial

N = 12

class S:
    """A jet in t=a**rho with rational coefficients through order N."""
    def __init__(self, c=0):
        if isinstance(c, S):
            self.c = c.c[:]
        elif isinstance(c, list):
            self.c = list(map(Q,c))[:N+1] + [Q(0)]*max(0,N+1-len(c))
        else:
            self.c = [Q(c)]+[Q(0)]*N
    def __getitem__(self,i):
        return self.c[i]
    def __add__(self,other):
        return S([x+y for x,y in zip(self.c,S(other).c)])
    __radd__ = __add__
    def __neg__(self):
        return S([-x for x in self.c])
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return (-self)+b
    def __mul__(self,b):
        if not isinstance(b,S):
            return S([x*b for x in self.c])
        c = [Q(0)]*(N+1)
        for i,x in enumerate(self.c):
            if x:
                for j,y in enumerate(b.c[:N+1-i]):
                    if y:
                        c[i+j] += x*y
        return S(c)
    __rmul__ = __mul__
    def inv(self):
        b = [1/self[0]]
        for j in range(1,N+1):
            b.append(-sum(self[i]*b[j-i] for i in range(1,j+1))/self[0])
        return S(b)
    def __truediv__(self,b):
        return self*S(b).inv()
    def D(self,rho):
        return S([rho*i*z for i,z in enumerate(self.c)])
    def comp(self,fn):
        assert self[0] == 0
        power,ans = S(1), S()
        for i in range(N+1):
            ans += power*fn(i)
            power = power*self
            if not any(power.c):
                break
        return ans
    def exp(self):
        return self.comp(lambda i:Q(1,factorial(i)))
    def atan(self):
        return self.comp(lambda i:Q((-1)**((i-1)//2),i) if i%2 else 0)
    def log1p(self):
        return self.comp(lambda i:Q((-1)**(i+1),i) if i else 0)

def data(x,y,rho,nu):
    # Independent algebra: H^2 from Raychaudhuri, V by its closed primitive.
    A,delta = Q(11,6),Q(1,6)
    m = rho*(rho+3)/3
    k = m/A
    e = (k*x).exp()
    ch = (e+e.inv())/2
    th = (e-e.inv())/(2*ch)
    ell = A*th+delta*th*th
    primitive = (A/k)*(ch-1).log1p()+delta*(x-th/k)
    ex = (-(x*x)).exp()
    p = x*x*ex/100
    dp = x*(1-x*x)*ex/50
    denom = 1+nu*y*y
    theta = y.atan()
    V = 3*(-primitive-p*theta).exp()/denom
    bx = ell+dp*theta
    by = 2*nu*y/denom+p/(1+y*y)
    vx,vy = x.D(rho),y.D(rho)
    q = vx*vx+vy*vy
    E = S(1)
    for j in range(1,N+1):
        E.c[j] = -sum(q[i]*E[j-i] for i in range(1,j+1))/(rho*j)
    friction = E.D(rho)/2+3*E
    rx = E*vx.D(rho)+friction*vx-V*bx
    ry = E*vy.D(rho)+friction*vy-V*by
    return rx,ry,E,V,q

def compute(rho,nu,sign):
    # Solve the original Klein-Gordon equations, then test the unused constraint.
    x,y = S([0,sign]),S()
    for j in range(2,N+1):
        rx,ry,*_ = data(x,y,rho,nu)
        ind = (rho*j)*(rho*j+3)
        x.c[j] = -rx[j]/(ind-rho*(rho+3))
        y.c[j] = -ry[j]/(ind-6*nu)
    rx,ry,E,V,q = data(x,y,rho,nu)
    for residual in (rx,ry,E*(3-q/2)-V,E.D(rho)+E*q):
        assert not any(residual.c)
    k = rho*(rho+3)/3/Q(11,6)
    assert x[2] == (k*k/2)/(2*rho*(2*rho+3)-rho*(rho+3))
    assert y[2] == Q(3,100)/(2*rho*(2*rho+3)-6*nu)
    assert E[0]==1 and E[1]==0 and E[2]==-rho/2
    # H^2 q / a^2 is Ric(k,k) for a normalized null ray.
    assert (E*q)[2] == rho*rho and (E*q)[3] == 4*sign*rho*rho*x[2]
    return x,y,E,V,q
def test():
    assert __debug__, "run with assertions on"
    # Rational bounds used in the trapping/exit proof and examples.
    assert (Q(21,10)*Q(1064,1000))**2+Q(718,1000)**2 < 6
    assert Q(708,1000)**2 > Q(1,2)
    assert 1+Q(4,3)+Q(4,3)**2/2 > 3
    assert Q(17,10)**2 < 3 < Q(18,10)**2
    assert Q(33,20)**2/3-1==Q(-925,10000) and Q(18,10)**2/3-1==Q(8,100)
    assert Q(19,10)**2/3-1>Q(1,5)
    assert Q(2)**2/3-1 == Q(1,3)
    assert Q(7,4)*(Q(7,4)+3)/3==Q(133,48)
    for rho in (Q(1),Q(7,4)):
        for nu in (Q(1,100),Q(1,3),Q(1,2)):
            neg,pos = [compute(rho,nu,s) for s in (-1,1)]
            for a,b in zip(neg,pos):
                for i in range(N+1):
                    assert a[i] == (-1)**i*b[i]
            x,y,E,V,q = pos
            print("rho",rho,"nu",nu,"x2",x[2],"y2",y[2],"Hsq2",E[2],
                  "null Ricci leading power",2*rho-2)
            if rho == 1:
                assert x[2] == Q(16,363)
                # Reflection leaves matching two-jets in H^2 but a nonzero
                # jump in the derivative of null Ricci measured in signed u.
                assert (E*q)[3]-(neg[2]*neg[4])[3] == 8*x[2] != 0
                assert E[3] != 0
    print("12 jets through order",N,"in a^rho, original KG, constraint, Raychaudhuri, parity OK")
    # Independent compactification check in rational coordinates.
    # h^2 = 4/((1+(T-r)^2)(1+(T+r)^2)).
    # (cos(t),sin(t),cos(chi),sin(chi))/h on parent.
    def vec(T,r):
        return ((1-T*T+r*r)/2,T,(1+T*T-r*r)/2,r)
    grid=[(Q(i,3),Q(j,2)) for i in range(-4,5) for j in range(4)]
    cases=0
    for T,r in grid:
        a,b,c,d=vec(T,r)
        assert a*a+b*b==c*c+d*d==(1+(T-r)**2)*(1+(T+r)**2)/4
        for S0,s in grid:
            e,f,g,h=vec(S0,s)
            for dot in (Q(-1),Q(-3,5),Q(0),Q(1)):
                # Child changes signs of a,b,c simultaneously, preserving identity.
                assert 2*(a*e+b*f-c*g-d*h*dot)==r*r+s*s-2*r*s*dot-(T-S0)**2
                cases+=1
    print(cases,"compactification identities OK")
    print("Finite algebra checks only. See proof.md for analytic and geometric arguments.")

if __name__=="__main__":
    test()
