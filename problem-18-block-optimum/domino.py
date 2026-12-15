"""Construct a matching certificate and check the two strict Farey tests.
Run with python3 domino.py. Add --write to regenerate the certificate.
"""
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
import json, sys
if not __debug__:raise SystemExit("Run with assertions enabled")
L=F(302622287,543514296)
H=F(329876098,592462561)
assert H.numerator*L.denominator-L.numerator*H.denominator==1
assert H.denominator+L.denominator>999999999>=max(L.denominator,H.denominator)
def fixed(q,r):
    return (r-1)*(1-q+q/r**2)-1
def error(q,r):
    return q**4+q**3*(1-q*q)*r/(r+q)-(1-q)**2
def bracket(q):
    m=10**32
    a,b=m,4*m
    assert fixed(q,F(a,m))<0<fixed(q,F(b,m))
    while a+1<b:
        t=(a+b)//2
        if fixed(q,F(t,m))>=0:b=t
        else:a=t
    return F(a,m),F(b,m)
def upper_sets():
    for bits in range(1,255):
        A=[u for u in range(8) if bits>>u&1]
        if all((u|v) in A for u in A for v in [1,2,4]):yield A
def event(A,probs):
    return sum(prod(t if i>>j&1 else 1-t for j,t in enumerate(probs)) for i in A)
def checks(q,R):
    p=1-q
    assert p>0 and 1<R and 1-q*q>=q
    for a,b,c in product((q,R),repeat=3):
        t=1+q/(c*(p+q/(a*b)))
        assert q<=t<=R
    for a in (1,R):
        for b,c in product((q,R),repeat=2):
            assert 1<=1+q/(b*(p+q/(a*c)))<=R
            assert 1<=1+q/(a*(p+q/(b*c)))<=R
    assert q<=1+q<=R
    sets=list(upper_sets())
    assert len(sets)==18
    for r in (1,R):
        w=(p*q,p*q/r,p*p)
        u=1-q*q
        hp=((p,p,u),(u,u,p),(u,u,u))
        values=[]
        for A in sets:
            gap=sum(t*event(A,d) for t,d in zip(w,hp))/sum(w)-event(A,(q,)*3)
            assert gap>0
            values.append((gap,A))
        print('D, a =',r,'tightest',min(values)[1],'slack',float(min(values)[0]))
        if r==R:assert min(values)[0]==-error(q,r)
def box():
    """Check all non-binding events uniformly on the narrow bracket.
    For each atom lower-bound all nonnegative numerator factors and bound
    the normalizing sum above. Each target atom is bounded above too.
    """
    lo,hi=bracket(L)[0],bracket(H)[1]
    assert lo>2 and hi<4
    aa=(1-H,1-L)
    bb=(1-H*H,1-L*L)
    for r,s in ((F(1),F(1)),(lo,hi)):
        wl=((1-H)*L,(1-H)*L/s,(1-H)**2)
        wu=((1-L)*H,(1-L)*H/r,(1-L)**2)
        h=((aa,aa,bb),(bb,bb,aa),(bb,bb,bb))
        gap=[]
        for A in upper_sets():
            if r>1 and A==[1,2,3,5,6,7]:continue
            target=sum(H**i.bit_count()*(1-L)**(3-i.bit_count()) for i in A)
            total=sum(w*sum(prod(a if i>>j&1 else 1-b for j,(a,b) in enumerate(v)) for i in A)
                      for w,v in zip(wl,h))
            gap.append(total/sum(wu)-target)
        assert min(gap)>F(1,10000)
        print('box',len(gap),'events, rigorous slack > 1/10000')
def make(q,r):
    p=1-q
    def vec(t):return [t.denominator,t.numerator,t.numerator]
    S=[vec(q),vec(r)]
    U=[[1,1,1],[r.numerator,r.denominator,r.numerator]]
    def directions(V):
        return {d:V if d in 'EN' else [[y,x,z] for x,y,z in V] for d in 'ENWS'}
    return {'p':str(p),'M':[[1,-1],[1,1]],'template':[[0,0],[0,1]],
            'core_rule':'first','cones':{'S':directions(S),'U':directions(U)}}
if __name__=='__main__':
    R=bracket(L)[1]
    r=bracket(H)[0]
    assert fixed(L,R)>=0 and error(L,R)<0
    assert fixed(H,r)<0 and error(H,r)>0
    print('lower',L,'R up',R,'gap sign',float(error(L,R)))
    print('upper',H,'R down',r,'gap sign',float(error(H,r)))
    q0=F(556788090446106685,10**18)
    q1=q0+F(1,10**18)
    assert L<q0<q1<H
    assert error(q0,bracket(q0)[1])<0<error(q1,bracket(q1)[0])
    checks(L,R)
    box()
    dest=Path(__file__).parent/'submission'/'certificate.json'
    cert=make(L,R)
    if '--write' in sys.argv:
        dest.parent.mkdir(exist_ok=True)
        dest.write_text(json.dumps(cert,indent=2)+'\n')
    assert json.loads(dest.read_text())==cert
    print('verified the certificate and both rational tests')
