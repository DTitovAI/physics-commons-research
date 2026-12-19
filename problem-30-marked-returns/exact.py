"""Exact checks for the supplementary entropy argument. Requires the interval checks too."""
import json,hashlib
from pathlib import Path
from fractions import Fraction as F
def ok(x):
    if not x:raise ValueError('exact check failed')
def unpack(n,E,links):
    raw=(Path(n)/'certificate.json').read_bytes()
    print(n,hashlib.sha256(raw).hexdigest())
    d=json.loads(raw)
    ok(F(d['E'])==E)
    H={v['name']:tuple(tuple(map(F,v[k])) for k in ('center','u','s')) for v in d['hsets']}
    ok(len(H)==len(d['hsets']) and set(H)==set().union(*map(set,links)))
    ok(len(links)==len(d['coverings']) and set(links)==set(map(tuple,d['coverings'])))
    return H
def route(a,b,p,k):
    L=[a]+[p+str(i) for i in range(k)]+[b]
    return list(zip(L,L[1:]))
def reflect(q):return q[0],-q[1]
def flip(h):return reflect(h[0]),reflect(h[2]),reflect(h[1])
def proj(h,d):
    c,u,s=[d[0]*a+d[1]*b for a,b in h]
    t=abs(u)+abs(s)
    return c-t,c+t
def separate(h,g):
    for a,b in h[1:]+g[1:]:
        x,y=proj(h,(b,-a))
        w,z=proj(g,(b,-a))
        if x>z or w>y:return True
    return False
def exp_lower(x):
    # Taylor's remainder is positive for even first omitted order.
    s=a=F(1)
    for k in range(1,44):
        a*=(-x)/k;s+=a
    return s
def bound(h,N):
    s=sum(exp_lower(F(h)*k) for k in N)
    ok(s>1)
    print('entropy above',h,'via',N,'lower sum minus one ~',float(s-1))
if __name__=='__main__':
    E=F(129,2500)
    H=unpack('submission',E,[('X','X')]+route('X','X','A',199))
    B=unpack('connectors',E,[(p,q) for r,n,t in [('X',11,'Y'),('Y',13,'X')]
             for p,q in zip([r]+[r+str(i) for i in range(1,n)],[r+str(i) for i in range(1,n)]+[t])])
    ok(H['X']==B['X'] and flip(H['X'])==B['Y'])
    marker=H['A99']
    for name,box in H.items():
        if name!='A99':ok(separate(marker,box))
        ok(separate(marker,flip(box)))
    for box in B.values():
        ok(separate(marker,box) and separate(flip(marker),box))
    print('both markers isolated, connector endpoints matched')
    bound('0.01968789',[1,200])
    bound('0.02199011',[1,200,212])
    unpack('two-stops',F(277,5000),[('0','0'),('1','1')]+route('0','1','A',99)+route('1','0','B',99))
    bound('0.03398717',[1,100])
