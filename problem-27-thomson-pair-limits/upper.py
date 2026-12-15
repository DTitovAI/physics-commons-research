"""Independent interval check of all ten upper bounds and relative gaps."""
from pathlib import Path
from flint import arb,ctx
from local import unit,dot
import json
def verify():
 assert __debug__
 ctx.prec=112
 root=Path(__file__).parent
 pts=json.loads((root/'submission/thomson.json').read_text())
 minor=json.loads((root/'minorants.json').read_text())
 assert pts.keys()==minor.keys() and len(pts)==10
 for key,data in pts.items():
  n=int(key)
  assert len(data)==n and all(len(p)==3 for p in data)
  x=[unit([arb(t) for t in p]) for p in data]
  E=arb(0)
  for i,p in enumerate(x):
   for j in range(i):
    s=2-2*dot(p,x[j])
    assert s>0
    E+=1/s.sqrt()
  m=int((10**6*E).ceil().unique_fmpz())
  a=minor[key]
  b=n*(n*a[0]-sum(a))//(2*10**7)
  assert b>0 and b<m and 10**6*(m-b)<64*b
  print(key,'%d.%06d'%divmod(m,10**6),'gap < %d ppm'%(-(-(m-b)*10**6//b)),flush=True)
if __name__=='__main__':verify()
