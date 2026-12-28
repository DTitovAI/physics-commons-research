"""Rational audit of the parameter cover and of every energy exclusion.
The ODE integrations themselves are checked by check.cpp. Use Python 3.9+.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from collections import defaultdict
from pathlib import Path
from functools import lru_cache
import sys

def require(cond, msg):
    if not cond:
        raise ValueError(msg)

def atan_bounds(k):
    v=sum(Q((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(20))
    return v,v+Q(1,41*k**41)

def C(t):
    return Q(1,2)/t**2+t

def split(v):
    # de Casteljau subdivision at 1/2 of Bernstein control coefficients
    L,R=[],[]
    while v:
        L.append(v[0]); R.append(v[-1])
        v=[(a+b)/2 for a,b in zip(v,v[1:])]
    return L,R[::-1]

def pos(v,depth=0):
    if min(v)>0:
        return 1
    require(v[0]>0 and v[-1]>0 and depth<42,'polynomial positivity')
    return sum(pos(x,depth+1) for x in split(v))

def positive_power(c):
    # c in increasing powers. Convert to Bernstein coordinates over [0,1].
    n=len(c)-1
    return pos([sum(c[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1))
                for i in range(n+1)])

@lru_cache(None)
def saddle_above(d,b):
    # 2u(1-du)(f_d(u)-b), for 0<=u<=1, 0<=d<=4/5
    require(0<=d<=Q(4,5),'mass scale')
    return positive_power([2,-2*(d+b),2*b*d,3-2*d**3,-d])

def setup():
    a,b=atan_bounds(5);c,d=atan_bounds(239)
    lo=Q(0x1921fb54442d18,2**51)
    hi=Q(0x1921fb54442d19,2**51)
    require(lo<16*a-4*d<16*b-4*c<hi,'pi')
    require(C(Q('.56'))<Q('2.16') and C(Q('.53'))>Q('2.30'),'energy ends')
    for d in (Q(0),Q('.8')):
        saddle_above(d,Q('2.16'))
    # 32/25 * (1 - 5d/8) - (1 - d^3)>0, d in [0,1].
    positive_power([Q(7,25),-Q(4,5),0,1])
    require(Q(8,5)+Q(25,128)+Q(1,2)<Q('2.30'),'trial radius')
    for d in (Q('.4'),Q('.6')):
        saddle_above(d,Q('2.28'))
    require(C(Q('.545'))<Q('2.23'),'fourth row')
    require(Q('.56')**3<Q('.176') and Q('.8')*Q('.56')**2<Q('.251'),'scales')
    require(Q('.8')**3>Q(1,2) and Q('.251')*Q('2.6')<1,'radial cutoff')
    require(2-Q('1.35')*(1+2*Q('.176'))>0 and 1/Q('1.35')>Q('.676'),'initial data')

# The mathematical specification, independent of the bisection scheme.
ROOTS=[tuple((Q(i),Q(j)) for i,j in zip(r.split()[::2],r.split()[1::2])) for r in (
    '0 .35 0 .8 .90 1.10',
    '.35 .53 0 .8 .70 1.15',
    '.53 .545 0 .6 .34 1.35',
    '.545 .56 0 .4 .34 .80',
    '.545 .56 .4 .6 .34 1.15',
    '.53 .56 .6 .8 .76 1.15')]

def base_cover():
    # Test open cells, edges and corners of the exact arrangement.
    def probes(i):
        ends=sorted({x for r in ROOTS for x in r[i]})
        return ends+[(l+h)/2 for l,h in zip(ends,ends[1:])]
    for a,b in product(probes(0),probes(1)):
        require(any(l<=a<=u and v<=b<=w for (l,u),(v,w),_ in ROOTS),'root gap')

def exact(s):
    # Printed double has 17 significant decimal digits.
    return Q.from_float(float(s))

def audit(path):
    audit_lines(Path(path).read_text().splitlines())

def audit_lines(lines):
    tag,p,na,nf=lines[0].split()
    require(tag=='config' and 4<=int(p)<=15 and min(int(na),int(nf))>=2,'header')
    groups=defaultdict(dict)
    for s in lines[1:]:
        r,sg,key,kind,*data=s.split()
        k=int(r),int(sg)
        require(key.startswith('r') and set(key[1:])<=set('012345') and len(key)<=34 and key not in groups[k],'bad key or duplicate')
        groups[k][key]=(kind,data)
    require(set(groups)==set(product(range(6),(-1,1,0))),'task missing')
    stats=defaultdict(list)
    for (i,sg),leaves in sorted(groups.items()):
        prefixes={s[:k] for s in leaves for k in range(1,len(s))}
        require(not prefixes.intersection(leaves),'overlapping paths')
        allnodes=prefixes.union(leaves)
        box=list(ROOTS[i])
        if sg:
            x=box[-1][int(sg>0)]
            box[-1]=(x,x)
        def walk(key,domain):
            if key not in leaves:
                sons=[j for j in range(6) if key+str(j) in allnodes]
                require(sons in ([0,1],[2,3],[4,5]),'uncovered child')
                axis=sons[0]//2
                a,b=domain[axis]
                require(a<b,'degenerate split')
                for j,v in zip(sons,((a,(a+b)/2),((a+b)/2,b))):
                    child=list(domain);child[axis]=v
                    walk(key+str(j),child)
                return
            kind,data=leaves[key]
            if kind=='E':
                require(i!=0 and len(data)==1 and domain[0][0]>0,'impossible exclusion')
                # Disregard the solver's reported slack. Certify the strict
                # inequality afresh using an exact rational polynomial.
                for d in domain[1]:
                    saddle_above(d,C(domain[0][0]))
                stats['skipped'].append(1)
                return
            require(kind=='I' and len(data)==5 and i!=4,'invalid integration leaf')
            n,hits=map(int,data[:2])
            reg,trans,gap=map(exact,data[2:])
            require(reg>0,'domain')
            if i==0:
                require(n==int(na) and hits==0,'angle coverage')
            else:
                require(1<=hits<=n<=3*int(nf) and trans>0,'crossing')
                stats['transverse'].append(trans)
            if sg:
                require(gap>Q(1,(100000 if i==0 else 1000000)) and gap<100,'endpoint')
                stats['angular' if i==0 else 'flight'].append(gap)
            stats['reg'].append(reg);stats['steps'].append(n)
            stats['left' if sg<0 else 'right' if sg>0 else 'domain'].append(1)
        walk('r',box)
    # Use deliberately rounded-down rational margins.
    print('order',p,'angular',na,'per unit',nf,'complete trees',len(groups))
    print('left',len(stats['left']),'right',len(stats['right']),'domain',len(stats['domain']),
          'excluded',len(stats['skipped']),'integrations',len(stats['reg']),'steps',sum(stats['steps']))
    for label in ('angular','flight','reg','transverse'):
        v=min(stats[label])
        k=(v*10**10)//1
        require(Q(k,10**10)<=v,'margin')
        print(label,'lower bound',str(Q(k,10**10)))
    print('PASS all split trees and energy exclusions')

if __name__=='__main__':
    setup();base_cover()
    print('PASS pi, saddle band, omitted row, start, seams and corners')
    for name in (sys.argv[1:] or ('cover-a.txt','cover-b.txt')):
        audit(name)
