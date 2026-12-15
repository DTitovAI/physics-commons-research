import numpy as np
from scipy.optimize import linprog
from scipy.special import eval_legendre
from scipy.signal import find_peaks
from scipy.optimize import brentq
from numpy.polynomial.legendre import legvander,legder,legval
import time,sys
from pathlib import Path
def fit(n,d):
 t=time.time()
 # maximize ((n-1)a0 - sum a_i)
 xx=np.cos(np.pi*np.arange(1,4*d+1)/(4*d))
 cuts=xx
 c=np.ones(d+1);c[0]=1.-n
 nodes=np.cos(np.pi*np.arange(1,12*d+1)/(12*d))
 for it in range(21):
  A=legvander(cuts,d)
  b=(2-2*cuts)**-.5
  r=linprog(c,A_ub=A,b_ub=b,method='highs-ds',options={'dual_feasibility_tolerance':1.e-8,'primal_feasibility_tolerance':1.e-9})
  if not r.success:
   print(r.message,flush=True); break
  coef=r.x
  coefd=legder(coef)
  def diff(x):return (2-2*x)**-1.5-legval(x,coefd)
  v=diff(nodes)
  ids=np.nonzero((v[1:]<0)&(v[:-1]>=0))[0]
  # simultaneous bisection
  l=nodes[ids+1];h=nodes[ids]
  for _ in range(22):
   x=(l+h)/2
   mask=diff(x)<0
   l=np.where(mask,x,l);h=np.where(mask,h,x)
  x=np.r_[x,-1]
  gap=(2-2*x)**-.5-legval(x,coef)
  e=(n+r.fun)/np.sqrt(n)
  print(n,d,it,len(cuts),sum(coef>0),round(e,10),gap.min(),round(time.time()-t,2),flush=True)
  key=Path(__file__).parent/f'lp{n}-{d}.npy'
  np.save(key,coef)
  if gap.min()>-5.e-9:break
  cuts=np.unique(np.r_[cuts[r.ineqlin.marginals<0],x,xx[::4]])
if __name__=='__main__':
 for arg in sys.argv[1:]:fit(*map(int,arg.split(',')))
