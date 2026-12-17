"""Locality and penalty mutation checks, independently of the depth test."""
from check import vertices, forward, penalized
from fractions import Fraction as Q
from collections import Counter,defaultdict

def tape(v):
    x,y,h,j=v
    pos=j if h[0] in 'Rr' else -j
    data=x[::-1]+'-'+y
    return tuple((c, 'p' if k<pos else 'f' if k>pos else h)
                 for k,c in enumerate(data,-len(x)))

def rule(v,w):
    # Determine projector support from the operation, including tests of unchanged entries.
    x,y,h,j=v
    s=1 if h[0] in 'Rr' else -1
    if h=='C': return -1,1
    if h in ('l0','l1','r'):
        if j: return sorted((s*j,s*(j-1)))
        if h=='r': return -1,1
        return 0,1
    return sorted((s*j,s*min(j+2,len(x))))

def weight2(v):
    x,y,h,j=v
    if h=='r' and j==len(x): return Q(1)
    if h=='C' and '-' not in x+y: return Q(1,400)
    return Q(1,400*(2*len(x)+2)**2)

def local(m):
    book=defaultdict(dict)
    enc={v:tape(v) for v in vertices(m)}
    pred=set()
    for v,S in enc.items():
        ws=forward(v)
        for w in ws:
            pred.add(w)
            a,b=rule(v,w)
            assert b-a<=2 and (b+m)//2-(a+m)//2<=1
            i,j=a+m,b+m+1
            A,B=S[i:j],enc[w][i:j]
            assert S[:i]+B+S[j:]==enc[w]
            r2=weight2(w)/weight2(v)/len(ws)
            key=(i,j,A,B)
            assert book[i,j].setdefault((A,B),r2)==r2
    # Apply projector patterns both ways to every legal spectator context.
    # Any image outside the structural subspace or excess occurrence fails.
    exp=Counter((S,enc[w]) for v,S in enc.items() for w in forward(v))
    found=[Counter(),Counter()]
    for (i,j),pairs in book.items():
        loc=defaultdict(list)
        for A,B in pairs:
            loc[A].append((B,0))
            loc[B].append((A,1))
        for S in enc.values():
            for B,rev in loc[S[i:j]]:
                W=S[:i]+B+S[j:]
                found[rev][(W,S) if rev else (S,W)]+=1
    assert exp==found[0]==found[1]
    def wrong(v):
        x,y,h,j=v
        return h[0]=='l' and j<len(x) and x[j] not in ('-',h[1])
    def live(v,omit):
        return (not penalized(v) or (omit and wrong(v))) and all(live(w,omit) for w in forward(v))
    good,bad=(sum(live(v,omit) for v in enc if v not in pred) for omit in (False,True))
    assert good==1 and bad>1
    print('m',m,'two-way edges',len(exp),'local patterns',sum(map(len,book.values())),
          'nullity',good,'without wrong-bit penalties',bad)

if __name__=='__main__':
    for m in range(1,6): local(m)
    # Dropping the reciprocal square-root in each split multiplies terminal mass by 2^m.
    m=20
    assert (2**m)*Q(1,400)>1
    print('m',m,'unnormalized terminal mass inflation without split normalization',2**m)
