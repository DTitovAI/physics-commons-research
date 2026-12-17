"""Signed-charge far-field and complementary determinant tests. Python standard library."""
from math import dist, sqrt
from random import Random
from itertools import combinations
random=Random(5578)

def inner(p,q):
    # Each atom is a uniform spherical shell of radius r. Distinct shells do not intersect.
    def entry(x,a,y,b):
        if x==y: return a*b/r
        assert dist(x,y)>2*r
        return a*b/dist(x,y)
    return sum(entry(x,a,y,b) for x,a in p for y,b in q)

r=0.07
T=[(-.41,0.,.1),(.41,0.,.1),(.0,.39,-.2),(.0,-.39,-.2)]
def cloud(shift,weights):
    return [((x+shift,y,z),a) for (x,y,z),a in zip(T,weights)]

def ratio(p,q,d):
    return 2*d**3*inner(p,q)/(inner(p,p)+inner(q,q))

# Positive interaction between opposite dipoles with zero monopoles.
values=[]
for d in (20,40,80,160,320):
    p=cloud(0,[1,-1,0,0])
    q=cloud(d,[-1,1,0,0])
    values.append(ratio(p,q,d))
assert min(values)>0 and max(values)<1.01*min(values)
print('neutral scaled cross terms',[round(x,6) for x in values])
largest=0
for i in range(3000):
    d=random.choice([20,40,80,160])
    a,b=([random.uniform(-1,1) for _ in range(3)] for _ in range(2))
    m=random.uniform(-1,1)/d
    p=cloud(0,a+[m-sum(a)])
    q=cloud(d,b+[-m-sum(b)])
    largest=max(largest,ratio(p,q,d))
assert 0<largest<1
print('signed pairs tested',3000,'scaled upper sample',round(largest,6))
# Wrong-sign control. Same-sign monopoles would violate any cubic estimate.
def wrong(d):
    z=[1,0,0,0]
    return ratio(cloud(0,z),cloud(d,z),d)
assert wrong(80)>15*wrong(20)
print('wrong-sign control growth',round(wrong(80)/wrong(20),6))
# Families with almost identical occupied supports.
j=22
code=[]
for i in range(50):
    row=set(range(2*j-1))|{2*j+i}
    for trial in range(500):
        a=set(random.sample(sorted(row),j))
        b=row-a
        if all(len(s-t)>2 for s in (a,b) for t in code):
            code.extend([a,b])
            break
    else:
        raise AssertionError('code generation')
    assert not a&b and a|b==row
mind=min(len(s-t)for s,t in combinations(code,2))
assert mind>=3
print('determinants',len(code),'minimum substitutions',mind)
