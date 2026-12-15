from shells import *
def family(n,k,flip):
 # D_k or C_k, user-free seeds
 G=[]
 for i in range(k):
  a=i*(2*np.pi/k)
  c,s=np.cos(a),np.sin(a)
  G.append(np.array([[c,s,0],[-s,c,0],[0,0,1]]))
 if flip:G.extend([np.diag([1,-1,-1])@x for x in G])
 G=np.array(G)
 poles=n%k
 assert poles<=2 and (not flip or poles!=1)
 h,r=divmod(n-poles,len(G))
 fix=[]
 if poles:fix.append([0,0,1])
 if poles>1:fix.append([0,0,-1])
 if r:
  assert r==k
  fix.extend((G[:k,0,:]).tolist())
 fix=np.array(fix).reshape(-1,3)
 def make(a):
  u=unit(a.reshape(-1,3))
  return np.vstack(((u@G).reshape(-1,3),fix))
 def fg(a):
  x=make(a)
  e,g=get(x,h)
  e*=len(G)
  if len(fix):
   q,_=get(np.vstack((fix,x[:-len(fix)])),len(fix))
   e+=q
  g-=x[:h]*(g*x[:h]).sum(1)[:,None]
  g/=np.linalg.norm(a.reshape(-1,3),axis=1)[:,None]
  return .5*e,len(G)*g.ravel()
 return h,fg,make
if __name__=='__main__':
 rng=np.random.default_rng(291)
 for text in sys.argv[1:]:
  n,k,flip,count=map(int,text.split(','))
  h,fun,make=family(n,k,flip)
  best=1e99
  for i in range(count):
   a=rng.normal(size=(h,3)).ravel()
   if not i:
    e,g=fun(a)
    assert abs(e-get(make(a))[0])<.00005
    b=rng.normal(size=a.size)
    assert abs((fun(a+b*1.e-7)[0]-fun(a-b*1.e-7)[0])/2.e-7-g@b)<max(10,abs(g@b)*.0001)
   sol=minimize(fun,a,method='L-BFGS-B',jac=True,options={'maxiter':850,'ftol':3e-16,'maxcor':17})
   if sol.fun<best-1e-7:
    best=sol.fun
    x=make(sol.x)
    key='r%d-%d'%(k,flip)
    keep(x,key)
    print(n,key,i,round(best,9),list(map(int,defects(x))),flush=True)
    if i<3:continue
    y,e,it=opt(unit(x+rng.normal(size=x.shape)*.0004))
    keep(y,key+'-open')
    print(n,'free',round(e,9),flush=True)
