"""Nine words per arm. Verify the review's obstruction and a control."""
from itertools import product
from math import exp,log,sqrt
words=list(product(('00','11','10'),repeat=2))
def ratio(cost,beta):
    d={(x,y):int(x[0]=='0')+int(y[1]=='1')+cost[x[1]+y[0]] for x,y in words}
    a=d.pop(('10','00')); b=d.pop(('11','10'))
    assert min(d.values())>=1
    s=sum(exp(-beta*t) for t in d.values())
    u=1+(a+b)/2; r=sqrt(1+((a-b)/2)**2)
    return log((s+exp(-beta*a)+exp(-beta*b))/(s+exp(-beta*(u-r))+exp(-beta*(u+r))))
for b in (1,12,60):
    x,y=[ratio({'00':0,'11':j,'10':1,'01':1},b) for j in (1,0)]
    print(b,'unequal',format(x,'.9g'),'matched equal',format(y,'.9g'))
    assert y<=1 and (b<12 or x>1)
