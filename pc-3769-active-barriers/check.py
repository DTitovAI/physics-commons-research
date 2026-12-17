"""Exhaustive local certificate. All combinatorial and matrix tests are integral."""
from graph import *
from functools import lru_cache

def tilebook():
    tbl=defaultdict(list)
    for e in (0,1):
        for n in range(1,5):
            p,L,x=data(n,4+e)
            if n==1:
                tbl[e,1].append(1)
                continue
            if n==4 and e:continue
            todo=[x]
            seen={x}
            for t in todo:
                if min(code(p,t))>0: tbl[e,n].append(t)
                for y,*_ in neighbors(t<<5,L+10):
                    assert y%32==0 and y>>(L+5)==0
                    y>>=5
                    if y not in seen:
                        todo.append(y)
                        seen.add(y)
    return tbl
T=tilebook()

def decodes(e,n,x):
    p,L,_=data(n,4+e)
    if not (0<x<1<<L and sector(x)==(n,sum(p))):return False
    word=code(p,x)+(0,)
    start=0
    for i,t in enumerate(word):
        if t<0:return False
        if t==0:
            width=p[i]-p[start]+1
            block=(x>>p[start])&((1<<width)-1)
            if block not in T[(e+start)%2,i-start+1]:return False
            start=i+1
    return True

def joins():
    count=0
    cases=0
    for (e,n),vals in list(T.items()):
        for x in vals:
            opts=[(n,x)]
            for r in range(1,5):
                p=data(n+r,e+4)[0]
                opts.extend((n+r,x+(y<<p[n])) for y in T.get(((e+n)%2,r),[]))
            for m,z in opts:
                L=data(m,e+4)[1]
                assert decodes(e,m,z)
                cases+=1
                for y,*_ in neighbors(z<<5,L+10):
                    assert not y%32 and decodes(e,m,y>>5)
                    count+=1
    return cases,count

def refl(x):
    return int(format(x,'014b')[::-1],2)
p=data(4)[0]
W={x for x in T[0,4] if code(p,x)[1]>=2}
representatives=sorted(x for x in W if x<refl(x))
def column(x):
    return Counter(y>>5 for y,*_ in neighbors(x<<5,24))
def localtest():
    assert set(map(refl,W))==W
    exits=set()
    for x in W:
        a=column(x)
        b=column(refl(x))
        assert {refl(z):v for z,v in a.items()}==b
        exits.update(set(a)-W)
        for y,i,u,v in neighbors(x<<5,24):
            assert 5<=i<=13
    assert all(refl(y)==y for y in exits)
    return sorted(code(p,x) for x in exits)

@lru_cache(None)
def dim(n,e=0):
    if not n:return 1
    return sum(len(T.get((e,m),[]))*dim(n-m,(e+m)%2)
               for m in range(1,min(n,4)+1))

if __name__=='__main__':
    print('tile counts by starting parity and length',
          [[len(T.get((e,m),[])) for m in range(1,5)] for e in (0,1)])
    print('single and double tile cases, directed local transitions',joins())
    print('core, odd dimension, exits',len(W),len(representatives),localtest())
    for x in representatives:
        print(code(p,x),'-',code(p,refl(x)))
    for n in (4,6,8,10):
        exact=explore(n)
        assert len(exact)==dim(n) and all(decodes(0,n,x) for x in exact)
        print('open',n,len(exact),'tiling',dim(n))
    print('minimum, maximum sector sizes on a window',
          min(map(len,blocks.values())),max(map(len,blocks.values())))
