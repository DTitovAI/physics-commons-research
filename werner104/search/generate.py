from boxes import *
from collections import Counter
from pathlib import Path
import json,gzip,os,sys

tag=sys.argv[1] if len(sys.argv)>1 else 'regenerated'
target_use=.4900
stats=Counter();last=time.time();start=last
data=[];valid=[];miss=[]
def compact(G,n):
 # Round a nearly deterministic partition. Subsequent correction is analytic.
 scale=10**13
 Z=np.rint(G*scale).astype(np.int64);Z[Z.argmax(0),np.arange(Z.shape[1])]+=scale-Z.sum(0)
 return [n,Z.argmax(0).tolist(),[[int(j)]+row.tolist() for j,row in enumerate(Z.T) if row.max()!=scale or row.min()<0]]
def export(tree,fn):
 with gzip.GzipFile(fn,'wb',mtime=0) as out:out.write(json.dumps(dict(tree=tree,witness=data,counts=stats,failed=miss),separators=(',',':')).encode())
def remember(G,n):
 t,m,Q=mass(G,n);sel=t>1e-11
 if np.min(G)<-1e-7 or t[sel].min()<1e-4:return None
 if np.max(abs(Q))>1e-7:return None
 G=np.where(sel[:,None],np.maximum(G,0),0)
 G/=G.sum(0)
 t,m,Q=mass(G,n);u=m/np.maximum(t[:,None],1e-10)
 if (u[2,1]<-1e-9 or u[3,1]>1e-9):return None
 if np.max(abs(Q))>1e-8:return None
 data.append(compact(G,n));valid.append((u,sel))
 stats['n%d'%n]+=1
 return len(data)-1
def ok(y,z,points):
 return np.all(((y[ix]*points).sum(1)>=target_use+1.5e-5)|(~z[ix]))
def checkpast(pts):
 if not valid:return None
 # Group in chunks to reduce the cost of testing stored witnesses.
 for i in range(len(valid)-1,max(-1,len(valid)-10),-1):
  if ok(*valid[i],pts):return i
 if len(valid)>10:
  if not hasattr(checkpast,'arr') or len(valid)-len(checkpast.arr)>=7:
   checkpast.arr=np.array([np.where(which[:,None],vec,0) for vec,which in valid])
   checkpast.use=(np.linalg.norm(checkpast.arr,axis=2)>1e-8)
  t=checkpast.arr;u=checkpast.use
  ids=np.arange(len(t))
  for first,last,j in [(0,2,0),(2,4,1),(4,8,2),(8,12,3)]:
   ids=ids[np.all(t[ids,j]@pts[first:last].T>=target_use+1.5e-5,axis=1)|~u[ids,j]]
   if not len(ids):return None
  return int(ids[0])
 return None
def rec(box,depth=0):
 global last
 stats['visited']+=1
 if time.time()-last>10:
  print('age %.1f'%(time.time()-start),'witnesses',len(data),'counts',stats,'loc',box,flush=True);last=time.time()
 p=prune(box)
 if p:
  stats['pruned']+=1;return -p
 w=widths(box);j=int(np.argmax(w));m=w[j]
 pts=endpoints(box)
 if m<=50:
  prev=checkpast(pts)
  if prev is not None:
   stats['reuse']+=1;return prev
 if m<=38:
  ns=[6] if m>24 else [8] if m>16 else [10] if m>10 else [12] if m>6 else [16] if m>4.2 else [20] if m>2.4 else [24] if m>1.5 else [30,36]
  for n in ns:
   stats['LP']+=1
   G=lp(n,box,r=target_use+.00007)
   if G is not None:
    i=remember(G,n)
    if i is not None and ok(*valid[i],pts):return i
    stats['rejected']+=1
 if m<0.72 or len(miss)>30:
  miss.append(box);print('FAIL',box,flush=True)
  if len(miss)>30:raise RuntimeError
  return -99
 # Penalize broad dimensions that are leaves of simple ordering constraints.
 if m>25 and w[0]>=22 and m<48:j=0
 return [j]+[rec(b,depth+1) for b in cut(box,j)]
if __name__=='__main__':
 try:
  ans=rec(root)
  export(ans,tag+'.json.gz')
  print('FINISHED',time.time()-start,len(data),stats,len(miss),flush=True)
 except Exception:
  export([],tag+'-partial.json.gz')
  raise
