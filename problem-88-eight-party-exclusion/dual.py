"""Reconstruct integer separating rows. Optional discovery code requiring SciPy."""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
from math import lcm,gcd
import json,sys
import numpy as np
from scipy.optimize import linprog

def data(k):
    X=list(range(1<<(k-1)))
    pairs=[sum(1<<i for i in I) for I in combinations(range(k),2)]
    four=[sum(1<<i for i in I) for I in combinations(range(k),4)]
    stars=pairs+four
    T=np.array([[min((q&t).bit_count(),(q&~t).bit_count()) for q in stars] for t in X],dtype=np.int64)
    return stars,len(pairs),T
def getrow(k,L,R):
    stars,n,T=arrays[k]
    full=(1<<k)-1
    more=[u for u in range(1,1<<(k-1)) if all(u&f and u&~f and f&~u and (u|f)!=full for f in L)]
    A=np.vstack([T[list(L)],-T[list(R)],-T[more]])
    N=len(L)+len(R)
    for count,mode in [(n,0),(len(stars),0),(len(stars),1),(len(stars),2)]:
        G=A[:,:count]
        objective=np.zeros(count)
        if mode==1:objective[n:]=-1
        if mode==2:objective=-G[:N].sum(axis=0).astype(float)
        if mode==2:
            res=linprog(objective,A_ub=-G,b_ub=np.zeros(len(G)),bounds=[(-1,1)]*n+[(-1,0)]*(count-n),method="highs")
        else:res=linprog(objective,A_ub=-G,b_ub=np.zeros(len(G)),
                  A_eq=G[:N].sum(axis=0,keepdims=True),b_eq=[1.0],
                  bounds=[(None,None)]*n+[(None,0)]*(count-n),method="highs")
        if not res.success:continue
        for den in [10**3,10**5,10**7,10**9]:
            vec=[Fraction(float(x)).limit_denominator(den) for x in res.x]
            scale=lcm(*(r.denominator for r in vec))
            u=[int(x*scale) for x in vec]
            g=gcd(*u)
            if g==0:continue
            u=[x//g for x in u]
            ev=G.astype(object)@np.array(u,dtype=object)
            if min(ev)>=0 and max(ev[:N])>0 and max(u[n:],default=0)<=0:
                return [[q,v] for q,v in zip(stars,u) if v]
    return None
if __name__=='__main__':
    from perm import parse,normal
    result=Path(sys.argv[1])
    arrays={k:data(k) for k in range(6,10)}
    rows={}
    if result.is_file():
        for k,L,R,z in json.loads(result.read_text()):
            if z:rows[k,tuple(L),tuple(R)]=z
    for arg in sys.argv[2:]:
        for l in open(arg):
            if not l.endswith('\n'): continue
            key=normal(*parse(l))
            if key not in rows:
                v=getrow(*key)
                if not v:print('no separator',key,flush=True)
                rows[key]=v
    result.write_text(json.dumps([[k,L,R,v] for (k,L,R),v in sorted(rows.items())],separators=(',',':'))+'\n')
    print('row count',len(rows),'failures',sum(z is None for z in rows.values()))
