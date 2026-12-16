"""Build three codes from orbit data and check their exact distances independently."""
from collections import Counter
from itertools import combinations,product
from pathlib import Path
import json

def rot(u):
    t=2*u
    return t^2047 if t&1024 else t

def blocks(c,fixed):
    g=[int(x)<<10 for x in fixed]
    L=[]
    for j in [0,2]:
        x,y=c[j:j+2]
        for _ in range(11):
            L.append((x^g[j],y^g[j+1]))
            x,y=rot(x),rot(y)
    return L+[(g[4],g[5])]

def rref(H):
    b={}
    for y in H:
        while y:
            i=y.bit_length()-1
            if i in b:y^=b[i]
            else:b[i]=y;break
    return b

def stabilizers(L):
    n=len(L)
    return [sum(((v>>i)&1)<<(j+n*k) for j,col in enumerate(L) for k,v in enumerate(col)) for i in range(13)]

def word(h,n=23):
    return ''.join('IXZY'[((h>>j)&1)+2*((h>>(n+j))&1)] for j in range(n))
def wt(h,n=23):
    return ((h|(h>>n))&((1<<n)-1)).bit_count()
def check(c,fixed):
    L=blocks(c,fixed)
    H=stabilizers(L)
    n=23
    assert len(rref(H))==13
    S={0}
    for x in H:
        S|={y^x for y in S}
    assert len(S)==8192
    assert all((((x>>n)&y)^((y>>n)&x)).bit_count()%2==0 for x in H for y in H)
    def shift(x):
        return sum((x>>j&1)<<(11*(j//11)+(j+1)%11 if j<22 else j) for j in range(23))
    assert all(shift(x)^(shift(x>>23)<<23) in S for x in H)
    hist=Counter(map(wt,S))
    assert min(i for i in hist if i)>4
    errors=[[(b,1<<i),(a,1<<(i+n)),(a^b,(1<<i)^(1<<(i+n)))] for i,(a,b) in enumerate(L)]
    seen={0:0}
    for t in (1,2):
        for sub in combinations(errors,t):
            for err in product(*sub):
                u=x=0
                for v,y in err:u^=v;x^=y
                assert u not in seen
                seen[u]=x
    assert len(seen)==2347
    n5=0
    for sub in combinations(errors,3):
        for (a,x),(b,y),(c,z) in product(*sub):
            u=a^b^c
            if u not in seen:continue
            w=seen[u]^x^y^z
            assert wt(w)==5 and all((((w>>n)&j)^((j>>n)&w)).bit_count()%2==0 for j in H)
            if w not in S:
                if not n5:print('weight-five logical operator',word(w))
                n5+=1
    assert n5 and n5%10==0
    print('weight-five logical count modulo phase',n5//10)
    print('stabilizer weights',sorted(hist.items()))
    return dict(n=23,k=10,d=5,stabilizers=list(map(word,H)))

def prime23():
    def mul(u,v):
        z=0
        while v:
            if v&1:z^=u
            v>>=1
            u*=2
            if u&2048:u^=2053
        return z
    a=1
    for i in range(89):a=mul(a,2)
    g=[1]
    for j in range(22):g.append(mul(g[-1],a))
    assert len(set(g))==23 and a!=1 and mul(g[-1],a)==1
    assert len({pow(2,i,23) for i in range(11)})==11
    def possible(y,b):
        seen={0}
        prev=[]
        for h in g:
            x=h^b
            z=mul(h,y)
            for u in (x,z,x^z):
                if u in seen:return False
                seen.add(u)
                for v in prev:
                    if u^v in seen:return False
                    seen.add(u^v)
            prev.extend((x,z,x^z))
        return True
    for b in (0,2048):
        count=sum(possible(y,b) for y in range(2,2048))
        print('prime 23, fixed rank',int(bool(b)),'tested 2046, passed',count)
        assert count==0

def main():
    prime23()
    data=[((1,54,29,581),'124012'),((1,150,43,360),'124012'),((1,38,163,115),'121416')]
    codes=[]
    for c,f in data:
        print('orbit representative',c,f)
        codes.append(check(c,f))
    loc=Path(__file__).parent/'submission'
    loc.mkdir(exist_ok=True)
    (loc/'codes.json').write_text(json.dumps({'codes':codes},indent=2)+'\n')
if __name__=='__main__':main()
