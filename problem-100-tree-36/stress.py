"""Independent finite checks of the four-leg normal form and certificate rejection."""
import json
from pathlib import Path
from itertools import product
from check import require,run,orbit,group
def det(m):
    a,b,c,d=m
    return (a*d-b*c)%3
def times(x,y):
    a,b,c,d=x;e,f,g,h=y
    return ((a*e+b*g)%3,(a*f+b*h)%3,(c*e+d*g)%3,(c*f+d*h)%3)
def inv(x):
    a,b,c,d=x
    return (d,-b,-c,a)
def cross(x,y):
    a,b,c,d=x;e,f,g,h=y
    return ((a*g-c*e)%3,(a*h-c*f)%3,(b*g-d*e)%3,(b*h-d*f)%3)
def neg(t):return tuple((-v)%3 for v in t)
m=[u for u in product(range(3),repeat=4) if det(u)]
pairs=[(a,b) for a,b in product(m,repeat=2) if (1+det(a)+det(b))%3==0]
n=0
for (a,c),(b,d) in product(pairs,repeat=2):
    if cross(a,b)!=neg(cross(c,d)):continue
    require(times(inv(a),b)==neg(times(inv(c),d)),'normal form')
    n+=1
require(n==24**3,'block count')
print(n,'isotropic block quadruples checked')
base=Path(__file__).resolve().parent
s=json.loads((base/'cone.json').read_text())
s['products'][0][2][0][1]+=1
try:run(s)
except ValueError as e:require(str(e)=='conic identity','wrong error')
else:raise ValueError('mutation should fail')
print('Perturbed multiplier rejected')
# Remove the entire orbit of the limiting input.
s=json.loads((base/'cone.json').read_text())
s['orbits']=[a for a in s['orbits'] if min(a)*75!= -13*sum(a)]
try:run(s)
except ValueError as e:require(str(e)=='noise 9/25','wrong error')
else:raise ValueError('routing case lost')
print('Missing input rejected')
