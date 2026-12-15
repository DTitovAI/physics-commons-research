from base import *
def mutations(n,c,all_choices=False):
 old=(2<<n)-1
 oriented={u:a for v,a in c.items() for u in [v,v^old]}
 for p,q in combinations((s for s,a in oriented.items() if a>0),2):
    d=p&q
    if d==0 or d==p or d==q or (not all_choices and oriented.get(d,0)>=0):continue
    x=p^d;y=q^d
    for z in range(n+1):
       if (p|q)>>z&1:continue
       # duplicate terminal z as n, purifier moves to n+1
       b={s+(1<<n if (s>>z)&1 else 0):t for s,t in c.items()}
       def cv(s):return (s if not s>>n&1 else s+(1<<n))
       t=extra(Counter(b),cv(x),cv(y),1<<n,cv(d))
       out=Counter()
       for s,v in t.items():out[s if not s>>(n+1)&1 else ((4<<n)-1)^s]+=v
       out=Counter({s:v for s,v in out.items() if v})
       yield (p,q,z),out
def signature(n,c):
 os=[(s,v) for t,v in c.items() for s in [t,(2<<n)-1-t]]
 f=[tuple(sorted((v,k.bit_count()) for k,v in os if k>>i&1)) for i in range(n+1)]
 return tuple(sorted((v,tuple(sorted(f[i] for i in range(n+1) if k>>i&1))) for k,v in os))
def starcheck(n,c):
 M=1<<n
 for pp in range(n+1):
    z={}
    for t,v in c.items():
        t=t if not t>>pp&1 else 2*M-1-t
        s=t
        while s>0:
            z[s]=z.get(s,0)+v;s=(s-1)&t
    if max(z.values())>0:return False
 return True
def candidates(n,c,all_choices=False):
 pool={}
 for key,t in mutations(n,c,all_choices):
    sig=signature(n+1,t)
    if sig in pool:continue
    if not starcheck(n+1,t):continue
    pool[sig]=(key,t)
 return list(pool.values())
if __name__=='__main__':
 w=pool(7,2)
 r=rows(7,w)
 for key,t in candidates(6,family(6),True):
    res=judge(7,t,w,r)
    if res[0]=='pass':print(key,describe(t),res)
