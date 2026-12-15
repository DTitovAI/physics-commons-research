from pathlib import Path
from grow import *
from star import dual
from satmap import sat
import json, contextlib,io
def ways():
 for a,b,c,d,e,f in product(range(4),repeat=6):
    z=[sum(1<<i for i,l in enumerate([a,b,c,d,e,f]) if j==l) for j in range(4)]
    if z[0] and z[1] and z[2] and z[0]<z[1]:yield tuple(z[:3])
def orient(c,n,p):
 def orient1(s):
    if p==n:return s
    return s if not s>>p&1 else ((1<<n)-1)^(s^(1<<p))
 return Counter({orient1(s):v for s,v in c.items()})
def scan(c):
 pool={}
 for pp in range(7):
    b=orient(c,6,pp)
    for a,e,d in ways():
        if d.bit_count()==1:continue
        r=extra(b,a,e,64,d)
        if len(set(labels(7,face(r)[0])))<8:continue
        if not starcheck(7,r):continue
        sig=signature(7,r)
        if sig not in pool:pool[sig]=((pp,a,e,d),r)
 return list(pool.values())
def test(c,key):
 with contextlib.redirect_stdout(io.StringIO()):
    v=dual(7,c)[0]
    if len(v)<126:return
    f=sat(7,c)
    if f is None:return
 print(*key,describe(c),len(f),flush=True)
 return [key,list(c.items()),f,v]
if __name__=='__main__':
 lst=scan(family(6))
 print('passed necessary checks',len(lst),flush=True)
 found=[]
 for key,c in lst:
    out=test(c,key)
    if out:found.append(out)
 Path('work/win.json').write_text(json.dumps(found))
