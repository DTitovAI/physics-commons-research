"""Exact finite checks for hidden phases and the graph-minor readout."""
from fractions import Fraction as F
from math import comb
from itertools import product
from collections import Counter

def wt(x):
    return bin(x).count('1')

def inspect(d, s):
    full = (1 << d)-1
    good = [a for a in range(1<<d) if wt(a)%2==0]
    # Independent enumeration of sign marginals and the Fourier transform.
    chars = [sum((-1)**wt(a & m) for a in good) for m in range(1<<d)]
    for keep in range(full):
        c = Counter(a & keep for a in good)
        assert len(c)==2**wt(keep) and len(set(c.values()))==1
    distribution=F(0)
    coherences=0
    for live in range(full+1):
        prob=s**wt(live)*(1-s)**(d-wt(live))
        masks=[u for u in range(full+1) if u & live==u]
        for x in masks:
            left=x
            right=live^x
            accepted=(wt(left)==wt(right)==d//2)
            if accepted:
                assert live==full and right==(full^left)
                distribution+=prob/len(masks)
            for y in masks:
                # Exact average over the d+1 roots of unity by orthogonality.
                factor=chars[x^y] if (wt(x)-wt(y))%(d+1)==0 else 0
                if x==y: assert factor==len(good)
                elif factor:
                    assert factor==len(good) and accepted and y==right
                    coherences+=1
                elif accepted: assert y!=right
    assert coherences==comb(d,d//2)
    assert distribution==s**d*F(comb(d,d//2),2**d)
    b=1
    while 1-(1-distribution)**b<=F(1,2): b+=1
    assert 1-(1-distribution)**(b-1)<=F(1,2)
    print('d',d,'survival',s,'weight',distribution,'first b',b,
          'p(b-1), p(b)',*[round(float(1-(1-distribution)**j),9) for j in (b-1,b)])
    return distribution

def fusion():
    # Two three-site trees (0-1-2 and 3-4-5) with one cross edge 1-4.
    # Draw all parity/X outcomes for the nonroots. Compare the decoded
    # root amplitudes using direct substitution, not a graph-state library.
    edges=[(0,1),(1,2),(3,4),(4,5),(1,4)]
    tested=0
    for flags in product(range(2),repeat=2*len(edges)+4):
        signs={}
        for bits in product(range(2),repeat=6):
            ports=[(bits[u]^flags[2*i],bits[v]^flags[2*i+1]) for i,(u,v) in enumerate(edges)]
            if any(a!=b for a,b in ports[:-1]): continue
            phase=ports[-1][0]*ports[-1][1]+sum(flags[10+i]*bits[j] for i,j in enumerate([1,2,4,5]))
            key=bits[0],bits[3]
            assert key not in signs
            signs[key]=(-1)**phase
        assert len(signs)==4
        assert signs[0,0]*signs[0,1]*signs[1,0]*signs[1,1]==-1
        tested+=1
    # X readout signs on ports are absorbed into vertex signs, including
    # arbitrary root Z byproducts. They cannot change the tested product.
    print('fusion records',tested)

def parity_compiler():
    # All degree <=3 polynomials on three bits with zero constant.
    from math import prod
    q=3
    rows=[m for m in range(1,1<<q)]
    M=len(rows)
    bits=lambda x,m:wt(x&m)%2
    count=0
    fourth=F(0)
    for subset in range(1<<M):
        f=[m for m in rows if (subset>>(m-1))&1]
        coeff=[sum((-1)**(wt(mask)-1)*(4//2**(wt(m)-1))
                   for m in f if mask&m==mask) for mask in rows]
        phases=[]
        for x in range(8):
            phase=sum(c*bits(x,m) for c,m in zip(coeff,rows))%8
            direct=4*(sum((x&m)==m for m in f)%2)
            assert phase==direct
            phases.append(1 if phase==0 else -1)
        encoded=[sum(bits(x,m)<<i for i,m in enumerate(rows)) for x in range(8)]
        wanted=[F(sum(phases[x]*(-1)**bits(x,z) for x in range(8))**2,64) for z in range(8)]
        fourth+=wanted[0]**2/(1<<M)
        actual=[F(0)]*8
        for y in range(1<<M):
            raw=sum(phases[x]*(-1)**bits(encoded[x],y) for x in range(8))
            out=0
            for i,row in enumerate(rows):
                if y>>i&1: out^=row
            actual[out]+=F(raw*raw,2**(M+q))
        assert actual==wanted and sum(wanted)==1
        count+=1
    assert fourth<=F(3,64)
    assert F(1,12)-F(100,3072)>F(1,24)
    assert F(1,5)+F(6,5*32)<F(1,4)
    print('cubic distributions',count,'fourth moment',fourth)
    # Product distributions in the common eigenbasis, including rejected packets.
    w=F(19683,80000)
    for n in range(1,7):
        dist=F(0)
        for seq in product(range(3),repeat=n):
            a=prod((1-w,w,0)[j] for j in seq)
            b=prod((1-w,w/2,w/2)[j] for j in seq)
            dist+=abs(a-b)/2
        assert dist==1-(1-w/2)**n
    print('local distinguishability: products 1 through 6 passed')

if __name__=='__main__':
    assert inspect(2,F(1))==F(1,2)
    for d in [2,4,6,8]: inspect(d,F(9,10))
    # An orbit-only rule on all sectors confuses total loss with a good outcome.
    d,s=4,F(9,10)
    orbit=lambda a:min(a,a^((1<<d)-1))
    false=sum((1-s)**(d-wt(l))*s**wt(l)/2**wt(l)
              for l in range((1<<d)-1) for a in range(1<<d)
              if a & l==a and orbit(a)==orbit(l^a))
    assert false==(1-s)**d==F(1,10000)
    print('false positive mass without weight test',false)
    fusion()
    parity_compiler()

def resolve():
    d,s=4,F(9,10)
    good=[a for a in range(16) if wt(a)%2==0]
    moments=[]
    for group in (good,range(16)):
        c={}
        for u in product([-1,0,1],repeat=4):
            # Common root on all rails and separate common root on rails 1,2.
            v=F(0)
            if sum(u)%5==0 and sum(u[:2])%5==0:
                val=sum((-1)**(sum(abs(t)*((a>>j)&1) for j,t in enumerate(u))%2) for a in group)
                v=F(val,len(group))
            if 0 in u and any(u):assert v==0
            if 0 not in u and sum(u)==0:c[u]=v
        moments.append(c)
    assert Counter(moments[0].values())=={0:2,1:4} and not any(moments[1].values())
    y=s**4*sum(moments[0].values())/16
    assert y==F(164025,1000000) and 1-(1-y)**3<=F(1,2)<1-(1-y)**4
    print('second rotation, w',y,'threshold b=4')
    # On a four-cycle compare route success and the weight of disconnected
    # supports, allowing full-rank coherent sectors as well as pure and diagonal.
    # Endpoints are opposite. Cut test enumerates all four possible cuts.
    edges=[(0,1),(1,2),(2,3),(3,0)]
    for w in [F(0),y,F(1,2),F(1)]:
        mass=[F(0),F(0)]
        for labels in product(range(3),repeat=4):
            pr=F(1)
            for t in labels:pr*=(w,(1-w)/2,(1-w)/2)[t]
            path=(labels[0]==labels[1]==0 or labels[2]==labels[3]==0)
            cut=any(all(v==0 or t!=0 for v,t in zip([side[i]^side[j] for i,j in edges],labels))
                    for side in [(1,a,0,b) for a,b in product(range(2),repeat=2)])
            assert cut!=path
            mass[int(path)]+=pr
        assert mass==[(1-w*w)**2,1-(1-w*w)**2]
    print('connectivity vs product-span cut: 81 block assignments, 4 weights')

if __name__=='__main__':resolve()
