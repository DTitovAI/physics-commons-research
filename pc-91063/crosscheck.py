"""A separate audit of the lifting obstruction. Decimal cosines are diagnostic.
check.py supplies the rigorous enclosure independent of this file."""
from decimal import Decimal as D, getcontext
from bisect import bisect_left,bisect_right
from pathlib import Path
from functools import lru_cache
from itertools import product
getcontext().prec=55
H=1<<30
S=10**26
tau=D('6.283185307179586476925286766559005768394338798750211642')
@lru_cache(None)
def trig(r):
    t=tau*(r%H)/H
    a=b=D(1)
    for j in range(1,45):
        a=-a*t*t/(2*j*(2*j-1))
        b+=a
    return int(S*b)
def halves(rows):
    state=[(0,)*8]
    for row in rows:
        state += [tuple(x+y for x,y in zip(u,row)) for u in state]
    return state
def separate(box):
    # All lifts modulo the first visit, without anchoring a repeated root by its center
    m=[(l+r)//2 for l,r in box]
    eps=sum(r-x for x,(l,r) in zip(m,box))
    ks=(4,5,7,8)
    vectors=[tuple(trig(k*j-a) for k in ks for a in (0,H//4)) for j in m]
    e=[(1000+6284*k)*eps*S//1000+22*H*1000 for k in ks for _ in range(2)]
    for start in range(22):
        base=[j+H*(i<start) for i,j in enumerate(m)]
        offsets=[v-(box[start][0]+4*H//5) for v in base]
        goal=[-sum(z*y for z,y in zip(offsets,row)) for row in zip(*vectors)]
        vv=[tuple(x*H for x in v) for i,v in enumerate(vectors)
            if i!=start and 5*(box[i][0]+H*(i<start)-box[start][1])<=3*H]
        left,right=halves(vv[::2]),sorted(halves(vv[1::2]))
        keys=[r[0] for r in right]
        for a in left:
            w=goal[0]-a[0]
            for j in range(bisect_left(keys,w-e[0]),bisect_right(keys,w+e[0])):
                if all(abs(a[k]+right[j][k]-goal[k])<=e[k] for k in range(1,8)):
                    raise ArithmeticError('surviving lift')
count=0
for line in Path(__file__).with_name('cells.txt').read_text().splitlines():
    mode,lo,hi,d,*x=map(int,line.split())
    boxes=list(zip(x[::2],x[1::2]))
    if mode==0:
        if len(boxes)==10:boxes.insert(2,boxes[2])
        boxes=[(-r,-l) for l,r in reversed(boxes)]+boxes
    if len(boxes)!=22:raise ValueError()
    separate(boxes)
    count+=22
print('Second lift enumeration with decimal trigonometry and sorted tuples:',count)
