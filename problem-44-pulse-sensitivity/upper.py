"""Second check of the explicit upper witness via two exact two-level rotations per segment."""
from fractions import Fraction
from pathlib import Path
import json
from flint import arb as R,acb as C,ctx
if not __debug__:raise RuntimeError('enable assertions')
ctx.prec=256
pulse=json.loads((Path(__file__).parent/'submission'/'pulse.json').read_text())
q=pulse['scale'];rows=pulse['segments']
assert set(pulse)=={'scale','segments'} and type(q)==int and 1<=q<=10**18 and 1<=len(rows)<=2048
assert all(all(type(k)==int for k in (d,x,y)) and d>0 and x*x+y*y<=q*q for d,x,y in rows)
T=Fraction(sum(z[0] for z in rows),q)
print('duration',T)
assert T<Fraction(14318767,10**6)
def norm(x):return x.real**2+x.imag**2
def column(k):
 a,b,c,e=C(1),C(0),C(0),C(0)
 for d,x,y in rows:
  if x==y==0:continue
  r=R(x*x+y*y).sqrt()
  h=r*d/(2*q*q)
  v=C(-y,-x)/r
  s,t=(k*h).sin(),(k*h).cos()
  # off-diagonal of the propagator in row 2 column 1 is v*sin(k h)
  def turn(u,w):
   return t*u-v.conjugate()*s*w,t*w+v*s*u
  i,j=turn(c,e)
  c=i-h*(s*a+v.conjugate()*t*b)
  e=j+h*(v*t*a-s*b)
  a,b=turn(a,b)
 assert (norm(a)+norm(b)).contains(1)
 return a,b,c,e
a,b,c,d=column(R(1))
g,h,i,j=column(R(2).sqrt())
z=a/abs(a)
errors=[norm(a-z)+norm(b),norm(g+z*z)+norm(h)]
derivatives=[norm(c)+norm(d),(norm(i)+norm(j))/2+norm(h)/4]
loss=1-norm(1+2*z.conjugate()*a-z.conjugate()**2*g)/16
print('state error squared',*[u.str(12) for u in errors])
print('derivative squared',*[u.str(12) for u in derivatives])
print('infidelity',loss.str(12))
assert all(x<R('1e-10') for x in errors+[loss])
assert all(x<R('1e-16') for x in derivatives)
print('PASS')
