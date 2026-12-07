"""Exact arithmetic for the inequalities in proof.md. Python 3, standard library."""
from fractions import Fraction as Q
from math import factorial, prod
from itertools import combinations

r = Q(1199, 100)
nodes = range(18)
def moment(f):
    # Newton expansion in binomial coefficients, verified on all possible lengths.
    v = [Q(f(k)) for k in nodes]
    out = 0
    for j in range(5):
        out += v[0] * r**j / factorial(j)
        v = [y-x for x,y in zip(v,v[1:])]
    assert not any(v)
    return out

def H(k): return k*(17-k)*(k-10)*(k-9)
def G(k): return k*(17-k)*(k-10)*(k-11)
def l(k): return Q(k*(k-9)*(k-10)*(k-16),17*8*7)
def u(k): return Q(k*(k-10)**2,17*49)
def b(k): return Q(k*(17-k)*(1-(k-10)**2),70)
for k in nodes:
    assert l(k) <= (k == 17) <= u(k)
    assert b(k) <= (k == 10)
    assert H(k)>=0 and G(k)>=0
assert moment(l)>Q('.298') and moment(u)<Q('.302')
assert moment(b)>Q('.6458')
assert moment(G)<Q('2.873') and moment(H)<Q('2.871')
assert moment(G)/G(3)<Q('.001222')
print('Bounds for p17, p10, p3, E[H], E[G] checked.')
m = min(H(17-d)*H(10+d) for d in range(1,7))
loss = Q('2.871')**2 / (m*Q('.298')) + Q('.001222')*Q('.302')/Q('.04')
assert m==88704 and Q('.6458')-loss > Q('.635')
assert 49*Q('.298')*Q('.635')/(Q('.298')+Q('.635'))>Q('9.93')
print('Prefix splicing and variance lower bound checked.')

def tail(h,k):
    s=0
    for t in range(8+h,18):
        if k<t or k in (10,17):
            continue
        err=(17-k)**2
        if t<=10: err=max(err,(k-10)**2)
        s+=(t-1-(3+h))*err
    return s

def envelope(h,k):
    return tail(h,9)*Q(G(k),G(9))+tail(h,11)*Q(H(k),H(11))

for h,B in enumerate(map(Q,['28.8','16.9','7.1','3.2'])):
    a=h+3
    assert sum(t-1-a for t in range(1,h+1))==-h*(h+7)//2
    assert sum(t-1-a for t in range(h+1,h+8))==0
    assert all(sum(t-1-a for t in range(h+1,j+1))<=0 for j in range(h+1,h+8))
    c=sum(t-1-a for t in range(h+8,11))
    assert (c,tail(h,9),tail(h,11))==[(15,576,792),(9,256,540),(4,0,324),(0,0,144)][h]
    assert all(tail(h,k)<=envelope(h,k) for k in nodes)
    bound=moment(lambda k:envelope(h,k))
    assert bound < B
    slack = r**3/6-a*r**2/2 + h*(h+7)//2*Q('9.93')-c*Q('1.96')-B
    assert slack > Q('1.75')
    print('h =',h, 'majorant mean',bound,'contradiction margin >',slack)

# Independent finite support test, with no use of the polynomial majorants.
# Vertices have at most five columns. Zero masses cover shorter supports.
def dual_vertices():
    target = [moment(lambda k:k**j) for j in range(5)]
    number = 0
    for support in combinations(nodes,5):
        weights = []
        for z in support:
            coef = [1]
            den = 1
            for y in support:
                if y==z: continue
                den *= z-y
                coef = [a-y*b for a,b in zip([0]+coef,coef+[0])]
            w=sum(a*b for a,b in zip(coef,target))/den
            if w<0:break
            weights.append(w)
        if len(weights)!=5:continue
        p = [Q(0)]*18
        for j,w in zip(support,weights):p[j]=w
        for d in range(5):assert sum(p[k]*k**d for k in nodes)==target[d]
        assert Q('.298') < p[17] < Q('.302') and p[10]>Q('.6458') and p[3]<Q('.001222')
        for h,B in enumerate(map(Q,['28.8','16.9','7.1','3.2'])):
            assert sum(p[k]*tail(h,k) for k in nodes) < B
        number+=1
    assert number==54
    print('Independent vertex test:',number,'nonnegative five-node representations.')
if __name__=='__main__':
    dual_vertices()
    print('PASS. All finite rational inequalities checked. See proof.md for the mathematical reductions.')
