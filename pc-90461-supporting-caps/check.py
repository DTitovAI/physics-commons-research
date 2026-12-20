"""Independent quadratures and limiting cases. Only the written proof is general."""
import math as m
from cmath import exp
assert __debug__
def integral(f,a,b,n=1024):
    return sum((1 if i in (0,n) else 4 if i%2 else 2)*
               f(a+(b-a)*i/n) for i in range(n+1))*(b-a)/(3*n)
def terms(g, q, pts):
    co = sum(integral(lambda t:g(t)*m.cos(q*t),a,b)
             for a,b in zip(pts,pts[1:]))
    der = sum(integral(lambda t:-t*g(t)*m.sin(q*t),a,b)
              for a,b in zip(pts,pts[1:]))
    defect = (2*q*m.sin(q)-q*q*m.cos(q))*co+q*q*m.sin(q)*der
    return co,der,defect
b = .32
hinges = [(0,.35),(.25,.2),(.625,.4),(.875,.6)]
nodes = [s for s,w in hinges]+[1.]
g = lambda t:b+sum(w*(1-max(t,s)) for s,w in hinges)
for q in (.12,1.3,m.pi,4.7,2*m.pi,10.2,17.3):
    co,der,num=terms(g,q,nodes)
    signed=b*m.sin(q)**2+sum(w*(1-m.cos(q)*m.cos(q*s)
                -s*m.sin(q)*m.sin(q*s)) for s,w in hinges)
    assert abs(num-signed)<1e-8 and signed>0
print("Seven hinge identities including integer multiples of pi.")
tri = lambda t:1-t
assert max(map(abs,terms(tri,2*m.pi,[0.,1.])))<1e-10
# A double crossing does not force circle vanishing. The diamond
# |x|+|y|<1 has transform 2 sinc((z1+z2)/2) sinc((z1-z2)/2).
a = 1.
kap = m.hypot(a,2*m.pi)
sinc = lambda z:m.sin(z)/z if z else 1.
assert abs(2*sinc((a+kap)/2)**2)>.001
print("Triangle profile at 2 pi has a double zero, diamond nonzero on horizontal ray.")
lo,hi=m.pi,1.5*m.pi
for _ in range(60):
    mid=(lo+hi)/2
    if m.sin(mid)-mid*m.cos(mid)>0:lo=mid
    else:hi=mid
assert abs(lo-4.4934094579)<1e-9
print("Twice first sinc critical point: %.10f"%(2*lo))
# A curved tube with asymmetric lengths, from Section 5.
def width(y):
    return 2*m.sqrt(max(0,1-y*y))*(1+.5*m.sin(10*y))
y=3*m.pi/20
dx=1e-4
assert width(y+dx)+width(y-dx)>2*width(y)
def transform(z1,z2):
    def f(t):
        y=m.sin(t)
        length=width(y)
        return (m.cos(t)*length*sinc(z1*length/2)*
                exp(1j*(2*y*y*z1+y*z2)))
    return integral(f,-m.pi/2,m.pi/2,2048)
for q in (2.,4.25,7.4):
    kap=m.hypot(a,q)
    # Integrate the symmetrized profile with t=sin(theta).
    co=integral(lambda t:2*m.cos(t)**2*m.cos(q*m.sin(t)),0,m.pi/2)
    de=integral(lambda t:-2*m.cos(t)**2*m.sin(t)*m.sin(q*m.sin(t)),0,m.pi/2)
    assert abs(transform(0,q).real-2*co)<1e-9
    c=2*q*m.sin(q)-q*q*m.cos(q)
    T=abs(c*co+q*q*m.sin(q)*de)
    K=m.pi*(17+m.sqrt(17)/kap)
    A=abs(c)/2
    B=q*q*abs(m.sin(q))*kap*m.sqrt(2*K)/(2*a)
    floor=(2*T/(B+m.sqrt(B*B+4*A*T)))**2
    sample=max(abs(transform(0,q)),abs(transform(a+kap,0)))
    assert 0<floor<=sample
    print("q %.2f, illustrative lower estimate %.9g, sample %.9g"%(q,floor,sample))
