"""A calibration graph. The analytic upper bound does not use this construction."""
from itertools import combinations
from decimal import Decimal as D, getcontext
from pathlib import Path
getcontext().prec=60
pi=D('3.14159265358979323846264338327950288419716939937510')
p=Path('submission')
p.mkdir(exist_ok=True)
b=32
n=16*b
def edge(i,j):
    x,y=divmod(i,b)
    X,Y=divmod(j,b)
    z=min(X-x,16+x-X)
    return (i,j)!=(0,1) and (z<5 or (z==5 and y!=Y))
deg=[n-1]*n
with (p/'graph.txt').open('w',encoding='ascii') as out:
    print('n',n,file=out)
    print('nonedges',file=out)
    for i,j in combinations(range(n),2):
        if not edge(i,j):
            print(i,j,file=out)
            deg[i]-=1
            deg[j]-=1
(p/'theta.txt').write_text(''.join(format((i//b)*pi/8,'.45f')+'\n' for i in range(n)),encoding='ascii')
print('n',n,'min',min(deg),'max',max(deg),'min-vertices',deg.count(min(deg)))
