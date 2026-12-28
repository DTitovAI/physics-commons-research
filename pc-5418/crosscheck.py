"""Floating-point diagnostics on explicit Gaussian pairs. No imports from check.py."""
from math import pi,gamma,exp,log
def fourier(pair,p):
 return [(w/a**p,1/a) for w,a in pair]
def G(pair,p,t):
 return sum(w/(a-1j*t)**p for w,a in pair)
def defect(pair,p):
 # RHS of (4) for a single g, summed over n=1..159.
 total=0
 for n in range(1,160):
  s=2*n
  h=sum(w*s**(p-1)*exp(-pi*a*s) for w,a in pair)
  hp=sum(w*s**(p-2)*(p-1-pi*a*s)*exp(-pi*a*s) for w,a in pair)
  total+=abs(h)/3+abs(hp)/pi
 return total*2*pi**p/gamma(p)
def run():
 assert __debug__
 count=0
 for d in (8,9,10,11,16,23,24):
  p=d/2
  for pair in ([(1,1)],[(1,0.7),(-0.45,1.2)],[(1+2j,1.25),(0.04-0.09j,0.61)]):
   dual=fourier(pair,p)
   for t in (-3,-1.1,-0.4,0.03,0.88,1.3,4):
    u=G(pair,p,t)
    v=(-1j*t)**(-p)*G(dual,p,-1/t)
    assert abs(u-v)<1e-11*(1+abs(u))
   # Direct integration of both (2) over the real line by t=tan(theta).
   from math import tan
   n=4096
   energy=0
   for j in range(n):
    t=tan(pi*((j+0.5)/n-0.5))
    energy+=(t**4-t**2)*(1+t*t)*sum(abs(G(q,p,t))**2 for q in (pair,dual))*pi/n
   transformed=0
   lhs=0
   for j in range(n):
    t=(2*j+1)/n-1
    a,b=[abs(G(q,p,t)) for q in (pair,dual)]
    transformed+=t*t*(1-t*t)*(abs(t)**(d-8)-1)*(a*a+b*b)*2/n
    lhs+=abs(t)*(1-abs(t)**(p-4))*(a+b)*2/n
   assert abs(energy-transformed)<1e-6*(1+abs(energy))
   assert lhs<=defect(pair,p)+defect(dual,p)+1e-7
   count+=1
 print("Gaussian pairs tested for phase, integrated inversion and sample defects",count)
 print("Floating-point diagnostics only. The proof is analytic.")
if __name__=='__main__':run()
