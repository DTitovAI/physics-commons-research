"""Exact bookkeeping on the decimal inputs and integer outputs, not the interval solver."""
from pathlib import Path
from fractions import Fraction as F
assert __debug__
here=Path(__file__).resolve().parent
def rows(file,cast):
    return [tuple(map(cast,l.split())) for l in (here/file).read_text().splitlines()]
c=rows("center.txt",F)
g=rows("gaps.txt",int)
assert len(c)==len(g)==454 and c[-1][0]==1
assert [i for i,k,n in reversed(g)]==list(range(len(c)))
assert min(k for _,k,_ in g)==99245 and all(n>=1 for i,k,n in g)
lo,hi=F("3.14159265358979"),F("3.14159265358980")
assert c[0][2]>F(".070")*hi*c[0][0]
x=h=w=F(0)
for y,b,v in c:
    assert y>x and b>h
    assert b+v < F('1.11')*lo*y and hi*(y-x)<F('.038')
    assert F('.001')*hi*y<v<min(F('.08')*lo*y,F('.02'),b)
    assert b+v+(hi*(y-x))**2/8<2
    assert (hi*(y-x))**2/2 <= v  # chord error <= t*v
    x,h,w=y,b,v
assert F('1.6346') < h-w < h+w < F('1.6716')
assert F('0.070')*F('10.4')>F('0.72')
print("ordered nodes",len(c),"observation cells",sum(n for i,k,n in g))
print("minimum gap in billionths",min(k for i,k,n in g))
print("rational width, chord and depth checks passed")
