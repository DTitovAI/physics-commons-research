"""Independent forward enumeration. Angle comparisons use half-angle sines."""
from fractions import Fraction as F
from math import factorial

def tick_table():
    out=[]
    for i in range(385):
        x=F(i,256)
        a=sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(8))
        b=a+x**17/factorial(17)
        assert 0<=a<=b
        out.append((4*a*a,4*b*b))
    return out

def build():
    chord=tick_table()
    def brackets(num,den):
        if num==0:return 0,0
        i=next(k for k,(a,b) in enumerate(chord) if a*den>num)
        assert 0<i and chord[i-1][1]*den<num
        return i-1,i
    gaps=[]; limits=[]
    for i in range(13,25):
        line=[]; cap=[]
        for j in range(13,25):
            line.append(min(brackets(144-(a-b)**2,a*b)[0]
                 for a in (i-1,i) for b in (j-1,j)))
            cap.append(brackets((i+j)**2-576,i*j)[1])
        gaps.append(line); limits.append(cap)
    return gaps,limits

def solve(gaps,L,cost):
    # Left to right sweep on all ticks. At the same tick the number
    # of unused lanes decreases. Closed lanes use a fixed sentinel.
    inf=5000
    def group(s):
        pos=min(s)
        return (pos, -s.count(pos))
    queue={}
    def insert(s,q):
        ij=group(s)
        block=queue.setdefault(ij,{})
        block[s]=max(q,block.get(s,0))
    insert(tuple(-v for v in L),0)
    best=0
    # Compute maximum achieved prefix score at each state instead of
    # the recursion for maximum possible suffix scores.
    while queue:
        key=min(queue)
        layer=queue.pop(key)
        for s,earned in layer.items():
            if earned>best:best=earned
            for t,now in enumerate(s):
                if now==inf:continue
                nxt=[]
                for j,d in enumerate(gaps[t]):
                    v=now+d
                    if v<s[j]:v=s[j]
                    nxt.append(v if v<=L[j] else inf)
                v=tuple(nxt)
                assert group(v)>key
                insert(v,earned+cost[t])
    return best

if __name__=='__main__':
    cost=[126,137,137,137,145,146,148,157,159,160,161,161]
    g,limits=build()
    values=[solve(g,l,cost) for l in limits]
    print("forward packing upper bounds",*values)
    assert values==[1562,1699,1699,1699,1803,1814,1833,1953,1975,1986,1997,1997]
    print("minimum slack",min(25*x-2*y for x,y in zip(cost,values)))
