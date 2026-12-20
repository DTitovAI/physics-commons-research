"""Optional numerical search for PC-90463. Only check.py is needed for verification.
Mode 2 adds the signed-complement inequalities. Search at rank 109 and depth one.
Entries in the candidate are checked as integers by the separate verifier.
"""
from math import comb, factorial
from collections import defaultdict
def ff(n,k):return comb(n,k)*factorial(k)
def key(a,b,c,d):return tuple(sorted((a,b,c)))+(d,)
def keys(n):
 return sorted({key(a,b,c,d) for d in range(0,n+1,2) for a in range(n-d+1) for b in range(n-d-a+1) for c in range(n-d-a-b+1)})
def kval(n,j,i):
 return sum((-1)**h*3**(j-h)*comb(i,h)*comb(n-i,j-h) for h in range(j+1))
def coef(a,b,c,d,n0,h,l):
 m=c+d
 if m<h:return 0
 u=sum(comb(c,h-g)*comb(d,g)*(-1)**g*2**(h-g) for g in range(h+1))
 v=sum(comb(l,p)*ff(m-h,p)*ff(n0,p)*ff(a,l-p)*ff(b,l-p)*(-1)**(l-p) for p in range(l+1))
 return u*v
def model(K=109,n=9,mode=0,R=120,depth=2):
 # sparse rows of homogeneous constraints with A0 positive
 import itertools as it
 keys0=keys(n)
 y={x:i for i,x in enumerate(keys0)}
 U=[y[key(i,0,0,0)] for i in range(n+1)]
 D=2**n
 seq=[(a,b,c,d,n-a-b-c-d,b+c+d,a+c+d,a+b+d,y[(v,w,x,d)]) for v,w,x,d in keys0 for a,b,c in sorted(set(it.permutations((v,w,x))))]
 def agg(f):
  u=defaultdict(int)
  for a,b,c,d,e,i,j,k,z in seq:u[z]+=int(f(a,b,c,d,e,i,j,k))
  return u
 eq={};ge={};blocks={}
 for k0 in range(n+1):
  row=agg(lambda a,b,c,d,e,i,j,k: K*(k==k0))
  row[U[k0]]-=D
  eq['idem'+str(k0)]=row
  row=agg(lambda a,b,c,d,e,i,j,k: K*(k==k0)*(k-2*d))
  if k0>=1:row[y[key(k0-1,1,0,0)]]-=D
  eq['same'+str(k0)]=row
  row=agg(lambda a,b,c,d,e,i,j,k: K*(k==k0)*(3*(n-k)-4*c))
  if k0<n:row[y[key(k0,1,0,0)]]-=D
  eq['outside'+str(k0)]=row
  if mode==1:
   for m,t in enumerate(keys0):
    a,b,c,d=t
    if 1 in (a+b+d,b+c+d,a+c+d):eq['pur'+str(m)]={m:1}
 eq['KL']={u:K*(3*n-4*i)-D*int(i==1) for i,u in enumerate(U)}
 for j in range(n+1):
  ge['u'+str(j)]={U[j]:1}
  ge['S'+str(j)]={u:(-1)**i*kval(n,j,i) for i,u in enumerate(U)}
  ge['B'+str(j)]={u:K*K*kval(n,j,i)-D*int(j==i) for i,u in enumerate(U)}
 for j in range(n):
  for shadow in (0,1):
   # sum_j tr^2 ((1+r_j) I-T_j), using an upper bound tangent in total impurity
   base=D//2-2*K
   scale=1000
   H=scale if mode==1 else R
   # r<=H/1000 bound, 2*1000 sum r_j <= n*t + 10^6 u1/t
   t=max(R//6,1)
   v={u:4*(n-i)*K*K*(-1)**(i*shadow)*kval(n-1,j,i)*1000*t for i,u in enumerate(U[:n])}
   v[U[0]]=kval(n-1,j,0)*(n*base**2*1000*t+base*(D//2)*n*t*t)
   v[U[1]]+=kval(n-1,j,0)*(base*(D//2)*1000000+(D//2)**2*1000*t)
   ge['R%d-%d'%(shadow,j)]=v
 if mode>=2:
  for flip in (0,1):
   for j in range(n):
    row=defaultdict(int)
    base=D//2-2*K
    row[0]=n*base**2*kval(n-1,j,0)
    row[U[1]]+=kval(n-1,j,0)*(D//2)*(8*K-D//2)
    for i in range(n):
     h=(-1)**(i*flip)*kval(n-1,j,i)
     if i: row[U[i]]+=4*(n-i)*K*K*h
     row[y[key(i,1,0,0)]]-=8*K*K*h
    ge['new%d-%d'%(flip,j)]=dict(row)
 ge['sigma']={U[0]:R*R,U[1]:-1000000}
 for h in range(n+1):
  for l in range((n-h)//2+1):
   if h+l>depth:continue
   for part in (0,1):
    N=n-part
    if h+2*l>N:continue
    for flip in (0,1):
     for neg in (0,1):
      # P / spin P / I-P; T / spin T / shifted complements
      mat=defaultdict(lambda:defaultdict(int))
      for a,b,c,d,e,i,j,k,m in seq:
       if e<part:continue
       f=coef(a,b,c,d,e-part,h,l)
       if not f:continue
       sig=(-1)**(flip*k)
       if part==0:
        fac=sig*K if not neg else (D*int(k==0)-sig*K)
       else:
        fac=4*K*sig*1000
        if neg:fac=D*(1000+R)*int(k==0)-fac
        fac*=e
       mat[i,j][m]+=f*fac
      blocks[(h,l,part,flip,neg)]=dict(mat)
 return keys0,eq,ge,blocks

import numpy as np,cvxpy as cp, json
from scipy.linalg import null_space
def solve(K,mode,R,dep):
 keys0,eq,ge,blocks=model(K,9,mode,R,dep)
 L=len(keys0); U=[keys0.index(key(i,0,0,0)) for i in range(10)]
 def vec(row):
  a=np.zeros(L)
  for k,v in row.items():a[k]=v
  return a
 def norm(u):return u/max(1.,np.max(abs(u)))
 A=np.array([norm(vec(v)) for v in eq.values()])
 N=null_space(A,rcond=1e-12)
 x=cp.Variable(N.shape[1])
 t=cp.Variable()
 y=N@x
 cs=[y[0]==1]; gl={}
 for name,v in ge.items():
  a=norm(vec(v))
  if np.linalg.norm(a@N)>1e-9:
   c=a@y>=0
   cs.append(c);gl[name]=c
 mats={}
 for name,mc in blocks.items():
  inds=sorted({i for i,j in mc})
  a=np.zeros((len(inds),len(inds),L))
  for (i,j),v in mc.items():a[inds.index(i),inds.index(j),:]=vec(v)
  length=np.sqrt(np.maximum(1.,np.max(abs(a),axis=2).diagonal()))
  a=a/(length[:,None,None]*length[None,:,None])
  d=len(inds)
  c=(cp.reshape(a.reshape(d*d,L)@y,(d,d),order='C')+t*np.eye(d)>>0)
  cs.append(c);mats[name]=(c,length)
 prob=cp.Problem(cp.Minimize(t),cs)
 try:prob.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_feas=1e-10,tol_gap_rel=1e-10,max_iter=150)
 except Exception as ex:print(str(ex)[:120],flush=True);return
 print(K,mode,R,dep,prob.status,t.value,N.shape,flush=True)
 if y.value is None:return
 print('distribution',np.round(y.value[U],9),flush=True)
 du={str(name):[z[0].dual_value.tolist(),z[1].tolist()] for name,z in mats.items()}
 return dict(spec=[K,mode,R,dep],matrix=du,scalar={k:float(v.dual_value) for k,v in gl.items()},obj=float(t.value))

import ast
def build(p):
 keys0,eq,ge,blocks=model(p["spec"][0],9,*p["spec"][1:])
 L=len(keys0)
 def vec(row):
  a=np.zeros(L)
  for k,v in row.items():a[k]=v
  return a
 def norm(u):return max(1.,np.max(abs(u)))
 a=np.zeros(L)
 terms={}
 for name,x in p['scalar'].items():
  v=vec(ge[name]); x=max(0.,x)/norm(v)
  terms[name]=x
  a+=v*x
 mats={}
 for name,(v,ll) in p['matrix'].items():
  M=np.asarray(v);d=len(M)
  v,U=np.linalg.eigh((M+M.T)*.5)
  H=(U*np.maximum(v,0)**.5)/np.array(ll)[:,None]
  mc=blocks[ast.literal_eval(name)]
  inds=sorted({i for i,j in mc}); V=H@H.T
  mats[name]=H.tolist()
  for (i,j),r in mc.items():
   a+=vec(r)*V[inds.index(i),inds.index(j)]
 A=np.array([vec(v) for v in eq.values()])
 normA=np.array([norm(v) for v in A])
 G=A/normA[:,None]
 coef=np.linalg.lstsq(G[:,1:].T,-a[1:],rcond=1e-12)[0]/normA
 r=a+A.T@coef
 print('target',p['obj'],'constant',r[0],'max residue',abs(r[1:]).max(),'l1',sum(abs(r[1:])),flush=True)
 print(sorted([(abs(z), keys0[i]) for i,z in enumerate(r) if i],reverse=True)[:5],flush=True)
 out=dict(spec=p['spec'],equality=dict(zip(eq,coef.tolist())),scalar=terms,matrix=mats)
 return out

from decimal import Decimal
from check import verify,bias
from hashlib import sha256
from pathlib import Path
if not __debug__: raise SystemExit('Assertions required.')
bias()
sol=solve(109,2,120,1)
if sol is None:raise SystemExit('Solver failed')
p=json.loads(json.dumps(build(sol)),parse_float=Decimal)
assert p['spec']==[109,2,120,1]
A=10**16
def rr(x,d):return int(round(x*A**d))
s={k:rr(x,2) for k,x in p['scalar'].items() if rr(x,2)}
e={k:rr(x,2) for k,x in p['equality'].items() if rr(x,2)}
M={}
for name,rows in p['matrix'].items():
 h,l,part,flip,neg=ast.literal_eval(name)
 assert len(rows)==10-h-2*l-part
 vs=[[rr(x,1) for x in row] for row in rows]
 M[''.join(map(str,[h,l,part,flip,neg]))]=vs
c=json.dumps(dict(equal=e,nonneg=s,gram=M),sort_keys=True,indent=1)+'\n'
constant,residual=verify(json.loads(c))
print('margin',-constant-6000*residual)
assert constant+6000*residual<0
print('sha256',sha256(c.encode()).hexdigest())
print('Same bytes as supplied certificate:',c.encode()==Path(__file__).with_name('certificate.json').read_bytes())
# No overwrite. A regenerated certificate may differ across numerical environments.
