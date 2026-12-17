"""Reduced numerical search over directional weights with a free slab width.
This only guides the choice of lambda. See the separate exact proof.
"""
import numpy as np
def run(lam):
 s=np.linspace(.001,1,120)[:,None];m=(1-s*s)**.5
 # u.x=-cos, u.z=sin
 th=np.linspace(0,np.pi,160)
 x=-np.cos(th);z=np.sin(th)
 d=1-lam*m*x
 r=lam*s*z/d
 c=(1-lam+2*lam*s*s)/(d*(1-r*r))
 base=(.5-s/3)
 top=(1-r)*base
 ttop=r*0
 # t fixed, reduce r as needed
 for t in np.linspace(.02,.97,64):
  f=(1-s/2)/t;G=2/(t*(3-t*t))
  # |m|^2+z^2<=1. require F+max(...) <=1
  # simple sufficient
  # nonnegative f >= G*m
  b1=(1-m)/(f+s*t-m*G)
  b2=(1+m)/(f+s*t+m*G)
  ok=f>=G*m
  u=np.minimum(r,np.minimum(b1,b2))
  cs=(1-r)/(1-u)
  val=cs*(base-u*(1-s/2)*t/2)
  mask=(val>top)&ok
  top[mask]=val[mask];ttop[mask]=t
 w=1/3+c*top/(2*s)
 i,j=np.unravel_index(w.argmin(),w.shape)
 print('lambda %.3f w %.6f at s %.3f theta %.3f, t %.3f'%(lam,w[i,j],s[i,0],th[j],ttop[i,j]))
 if lam==2/3:
  # The smallest grid width .02 can miss a better narrow correction.
  v=s[i,0]
  u=r[i,j]
  V=base[i,0]
  t=u*V/(.5-v/4)
  print("proportional width at this pair %.8f, harmonic guarantee %.9f"%(t,1/3+c[i,j]*V*(1-u*u)/(2*v)))
 return s[:,0],w.min(axis=1),ttop[np.arange(len(s)),w.argmin(axis=1)]
if __name__=='__main__':
 for l in [.54,.6,2/3,.70,.74]:
  s,w,t=run(l);print(np.round(w[49::50],5),flush=True)
