from shells import *
import itertools
def tet(n,mode):
 s0=np.array(list(itertools.product([1,-1],repeat=3)))
 sign=s0[s0.prod(1)==1]
 G=np.array([np.diag(row)@np.roll(np.eye(3),k,axis=1) for k in range(3) for row in sign])
 take=(n%12)
 fix={0:[],4:sign,8:s0,6:np.vstack([np.eye(3),-np.eye(3)])}
 c0=np.array(fix[take]).reshape(-1,3)
 h=(n-len(c0))//12
 if mode:
  if mode==1:q=np.diag([1,1,-1])
  elif mode==2:q=np.eye(3)[[1,0,2]]
  else:q=-np.eye(3)
  b=mode-1
  u=h//2-b
  v=h-2*u
  assert (mode!=3 or v==0) and take!=4
 else:u=h;v=0
 def make(a):
  x=unit(a.reshape(-1,3))
  if v:
   if mode==1:x[u:,2]=0
   elif mode==2:x[u:,0]=x[u:,1]
   x[u:]=unit(x[u:])
  if mode:x=np.vstack([x,x[:u]@q])
  return x
 def points(x):
  a=(x@G).reshape(-1,3)
  if len(c0):a=np.vstack((a,unit(c0)))
  return a
 def fg(a):
  y=make(a)
  x=points(y)
  e,g=get(x,h)
  if len(c0):
   ex,gfix=get(np.vstack((x[-take:],x[:-take])),take)
   e+=ex/12
   g[:]+=0
  # the ordered sum is twice the total. g contains contributions from all fixed points
  if mode:
   g[:u]+=g[-u:]@q
   g=g[:u+v]
  a0=a.reshape(-1,3).copy()
  if v:
   if mode==1:a0[u:,2]=0
   if mode==2:a0[u:,0]=a0[u:,1]
  x0=y[:u+v]
  g-=x0*(g*x0).sum(1)[:,None]
  g/=np.linalg.norm(a0,axis=1)[:,None]
  if v:
   if mode==1:g[u:,2]=0
   if mode==2:g[u:,1]+=g[u:,0];g[u:,0]=0
  return e*6,12*g.ravel()
 return u,v,fg,lambda a:points(make(a))
if __name__=='__main__':
 seed=int(sys.argv[1]);rng=np.random.default_rng(seed)
 for text in sys.argv[2:]:
  n,mode,count=map(int,text.split(','))
  u,v,fun,make=tet(n,mode)
  best=1e99
  for i in range(count):
   a=unit(rng.normal(size=(u+v,3))).ravel()
   if i==0:
    x=make(a);e,g=fun(a);assert abs(e-get(x)[0])<1e-6
    b=rng.normal(size=a.shape);de=fun(a+b*1.e-7)[0]-fun(a-b*1.e-7)[0];assert abs(de/2.e-7-b@g)<max(.5,abs(b@g)*1e-5)
   r=minimize(fun,a,method='L-BFGS-B',jac=True,options={'maxiter':750,'ftol':2e-16,'maxcor':12})
   if r.fun<best:
    best=r.fun
    x=make(r.x);keep(x,'t%d-%d'%(mode,seed))
    print('sym',n,mode,i,round(best,9),list(map(int,defects(x))),flush=True)
    z,ez,_=opt(x+1e-4*rng.normal(size=x.shape))
    keep(z,'release-%d'%seed)
    print('free',n,round(ez,9),flush=True)
