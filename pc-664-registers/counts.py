"""Bond transfer vs. combinatorial lengths. No construction of eigenvectors."""
from collections import defaultdict
from math import comb
import model as t

def C(n,k):
    return comb(n,k) if 0<=k<=n else 0

def formula(n,w):
    b=C(n,w)
    fast=2*(n+1)*2**n*b
    carry=2*(2**(n+1)-1)*b
    turn=2*(n+1)*b
    peel=2*sum(C(n-j,w-i) for j in range(n+1) for i in range(j+1))
    def g(p,i):
        return p+1+(2*i+1)*(p-i+1)
    reverse=n+1+g(n,w)+sum(C(n-p-2,w-i-1)*g(p,i) for p in range(n-1) for i in range(p+1))
    return fast+carry+turn+peel+reverse

def by_graph(top):
    # Keep length, weight, last letter and number of heads only.
    v={('S',0,0):1}
    for j in range(top+1):
        u=defaultdict(int)
        for (x,w,h),c in v.items():
            for y in t.after[x]:
                if y in t.markers:continue
                a=h+int(y in t.heads)
                if a<=1:u[y,w+int(y in t.one),a]+=c
        v=u
        z=defaultdict(int)
        for (x,w,h),c in v.items():
            if h==1 and 'E' in t.after[x]:z[w]+=c
        yield j,z

def local_check():
    # Exhaust the two outer neighbours of each rule.
    counts=[0,0]
    for a,b,ex in t.rules:
        for x in t.alphabet:
            for y in t.alphabet:
                u=(x,)+a+(y,);v=(x,)+b+(y,)
                ok=t.defects(u)==t.defects(v)
                counts[int(ok)]+=1
                if ok:assert t.charge(u)==t.charge(v) and t.weight(u)==t.weight(v)
    print('guard allowed',counts[1],'blocked',counts[0])
    # The individual bad-bond projectors and even the excess over the terminal
    # marker need not commute. Find a witness away from a tape end.
    for a,b,ex in t.rules:
        for x in t.alphabet:
            for y in t.alphabet:
                u=(x,)+a+(y,);v=(x,)+b+(y,)
                if 'E' in u or 'S' in u or t.defects(u)!=t.defects(v):continue
                a1=[t.bad(l,r) for l,r in zip(u,u[1:])]
                a2=[t.bad(l,r) for l,r in zip(v,v[1:])]
                if a1!=a2:
                    print('mobile defect',u,a1,'->',v,a2)
                    return True
    return False

if __name__=='__main__':
    assert __debug__
    print('extra wall motion',local_check())
    count=0
    for n,z in by_graph(64):
        if n<2:continue
        assert set(z)==set(range(n+1))
        for w,c in z.items():
            assert c==formula(n,w),(n,w,c,formula(n,w))
            count+=1
        if n in (2,6,10,16,32,64):
            print('n',n,'middle sector linear words',z[n//2])
    print('band counts agree',count)
