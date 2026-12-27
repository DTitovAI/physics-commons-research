"""Finite arithmetic and stress tests. No numerical inference of dimension."""
from fractions import Fraction as Q
from itertools import product
from math import sqrt, log

c=Q(51,1000)
theta=c/(1-c)
bad=Q(1,400)
good=Q(1,50)
assert 2*theta<1 and 2*theta**2<1
assert 35**2 < 80**2*Q(1,5) < 80**2*Q(3,10) < 44**2
assert (1+c)*good<min(Q(1,44),Q(1,20),Q(3,100))
assert (1+c)*bad < Q(27,10000) < theta**2
assert max(Q(1,20),Q(1,35),Q(3,100))<c
# h >= log(68/45) > H(9/10), exponentiated after multiplying by 10.
assert Q(68,45)**10>Q(10,9)**9*10
assert theta**20<bad**9*good
print("exact margins OK, theta^2",float(theta**2),
      "entropy floor",log(68/45),"bad-frequency cap 9/10")
# Compare certificates made from the displayed loose constants.
count=0
for word in product((bad,good),repeat=10):
    value=Q(1)
    for b in word:
        value*=theta**2/b
    assert (value>1)==(word.count(bad)==10)
    count+=1
print("10-symbol distortion products checked",count)

# Nonlinear scalar boundary problem. Check both derivative and secant recursions
# against differences between two solutions, with no matrix products assumed.
def solve(word,start,end):
    n=len(word)
    xs=[0.0]*n+[end]
    for step in range(40):
        xs=[e*sqrt(.25+(xs[i+1]+(xs[i-1] if i else start))/40)
            for i,e in enumerate(word)]+[end]
    return xs
worst=0.0
for word in product((-1,1),repeat=5):
    for start in (-.95,0,.95):
        x=solve(word,start,.81)
        z=solve(word,start,-.81)
        v=0.
        factor=1.
        for i in range(len(word)):
            b=1/(40*(x[i]+z[i]))
            A=b/(1-b*v)
            assert good<abs(A)<theta
            v=b+b*v*A
            factor*=A
            assert abs(v)<theta
        err=abs((x[0]-z[0])-factor*1.62)
        worst=max(worst,err)
assert worst < 2e-15
print("96 finite secants, max absolute residual",format(worst,".3g"))
# A zero drift sequence can have unbounded peaks. This alone says nothing about holonomy.
# +1,-1 in blocks of increasing equal lengths gives peak sum j in j^2 steps.
total=0
peak=0
for j in range(1,501):
    total+=j
    peak=max(peak,total)
    total-=j
assert total==0 and peak==500
print("zero-drift stress test, peak log product",peak,"in",500*501,"positions")

# Section 6. Graph denominators lie between 34 and 45.
base_low,base_high=Q(1,45),Q(1,34)
for w in (Q(27,10000),Q(3,100)):
    norm_product=max(base_high,w)*max(base_high,Q(1,20))
    assert norm_product<=Q(3,2000)<min(base_low,w,Q(1,20))
assert Q(3,2000)/Q(27,10000)==Q(5,9)
assert Q(3,2000)/base_low==Q(27,400)
print("actual graph norm product <= 3/2000, ratios <= 5/9 and 27/400")
