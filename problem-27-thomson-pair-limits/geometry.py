"""Exact comparison with the necessary geometric two-bin inequality."""
from fractions import Fraction as F
from pathlib import Path
import json
a,b=F(119,1000),F(125,1000)
assert b*b<2*a*a
assert (1-(a*a-(b-a)**2)/(2*b*b))/(1-b*b/4)<F(14,25)
assert 1-F(1,2)*(F(44,49))**2>F(14,25)
assert 1-b*b/(2*a*a)-b*b/4>F(2,5)
r,m=json.loads(Path(__file__).with_name('measure.json').read_text())
assert len(m)+1==len(r) and sum(m)==971*10**12
def mass(l,h):
 # No occupied bin straddles these cut points.
 assert all(not (r[i]<k<r[i+1] and v) for i,v in enumerate(m) for k in (l,h))
 return F(sum(v for i,v in enumerate(m) if l<=r[i] and r[i+1]<=h),10**12)
Q=486*mass(0,119000)
M=486*mass(119000,125000)
assert Q==0 and M>3*972-8+9*Q
assert M==F(2908359577304928,10**12)
print('short pairs 0, annulus pair equivalent',M,'> 2908')
