"""Use python3 -B exhaustive.py, in this folder, without optimization."""
from model import *
from collections import Counter
from math import comb

def inspect(n):
    hist=Counter()
    states=set(legal(n))
    for x in states:
        assert charge(x)==(1,1,1,1)
        hist[weight(x)]+=1
        for rev in (False,True):
            out=list(edges(x,rev))
            assert len(out)==1,(x,rev,out)
            y,z=out[0]
            assert charge(y)==charge(x) and weight(y)==weight(x)
            assert list(edges(y,not rev))==[(x,z)],(x,y,rev)
    for w in range(n+1):
        x=entry(n,w);ini=x;total=0;last=-1;g=0
        for j in range(hist[w]):
            a=rot(x,x.index('S'))
            states.remove(a)
            if a[1]=='F':
                v=sum(int(b[1])<<i for i,b in enumerate(a[2:-1]))
                y=sum(int(b[2])<<i for i,b in enumerate(a[2:-1]))
                if y==0:
                    assert v>last
                    last=v
                    start=j;phase=total
                assert j-start==(2*n+6)*y-2*bin(y).count('1')
                assert total-phase==sum(bin(t).count('1') for t in range(y))+sum(((v>>i)&1)*(y>>(i+1)) for i in range(n))
                g+=1
            (x,z),=edges(x)
            total+=z
        assert x==rot(ini,1),(w,x,ini)
        assert g==comb(n,w)*2**n
        assert total==comb(n,w)*n*2**(n-1)+(comb(n-1,w-1) if w else 0)*(2**n-1)
    assert not states
    print('n',n,'linear words',sum(hist.values()),'ring words',(n+3)*sum(hist.values()),'cycles',len(hist),'sizes',*(hist[w] for w in range(n+1)),flush=True)

if __name__=='__main__':
    assert __debug__
    print('site dimension',len(alphabet),'forward rules',len(rules))
    for a,b,c in rules:
        assert weight(a)==weight(b) and len(a)==len(b)
        for h in [['S'],['E'],heads]:
            assert sum(t in h for t in a)==sum(t in h for t in b)
        assert sum(t in heads for t in a)==1
    for n in range(2,7):inspect(n)
