"""Certify the global finite-strip minigap by banded Hermitian inertia (Arb)."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from flint import acb, arb, ctx

ctx.prec=256


def exact(q):
    q=F(q)
    return arb(q.numerator)/q.denominator


def entries(rows,p):
    phase=acb(exact(p)).exp_pi_i()
    back=phase.conjugate()
    rt=arb(3).sqrt()
    pairing=[acb(4),acb(-2,2*rt),acb(-2,-2*rt)]
    values=[]
    for n in range(rows):
        o=6*n
        for j,v in enumerate(pairing):
            values.append((o+2*j,o+2*j+1,v))
        hop=[(0,2,acb(-1)),(2,4,acb(-1)),(0,4,-(1+back*back))]
        if n+1<rows:
            hop.extend([(0,8,-back),(4,8,-phase)])
        for a,b,v in hop:
            for j in (0,1):
                values.append((o+a+j,o+b+j,v))
    return values


def inertia(rows,sparse,energy,shift):
    """Banded Hermitian LDL*, rejecting every indeterminate pivot."""
    count=rows*6
    width=8
    bands=[[acb(0) for _ in range(width+1)] for _ in range(count)]
    e,delta=exact(energy),exact(shift)
    for i in range(count):
        bands[i][0]=acb(6+delta-(e if i%2==0 else -e))
    for i,j,value in sparse:
        bands[i][j-i]=value
    neg=0
    for i in range(count):
        pivot=bands[i][0].real
        if pivot<0:
            neg+=1
        elif not pivot>0:
            return None
        end=min(width,count-i-1)
        for j in range(1,end+1):
            x=bands[i][j]
            if x.is_zero():
                continue
            row=bands[i+j]
            row[0]-=acb((abs(x)**2)/pivot)
            l=x.conjugate()/pivot
            for k in range(j+1,end+1):
                row[k-j]-=l*bands[i][k]
    return neg


def global_line(rows,energy,index):
    stack=[(F(0),F(1))]
    leaves=0
    depth=0
    while stack:
        lo,hi=stack.pop()
        center=(lo+hi)/2
        span=5*(hi-lo)  # half width times 10; an absolute row-sum bound on H'(p).
        m=entries(rows,center)
        if inertia(rows,m,energy,span)==index and inertia(rows,m,energy,-span)==index:
            leaves+=1
            depth=max(depth,(hi-lo).denominator.bit_length()-1)
            continue
        if center.denominator>2**30:
            raise ArithmeticError(f'could not verify index {index} near {float(center)}')
        stack.extend(((lo,center),(center,hi)))
    return dict(energy=str(energy),negative_index=index,intervals=leaves,deepest_bisection=depth)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--save',type=Path,required=True)
    args=ap.parse_args()
    rows=12
    elo,ehi=F(3380084,10**6),F(3412597,10**6)
    bound=[global_line(rows,e,12) for e in (elo,ehi)]
    witnesses=[]
    for p,e,expected in [(F(653381,10**6),elo-F(1,10**6),11),
                         (F(654296,10**6),ehi+F(1,10**6),13)]:
        index=inertia(rows,entries(rows,p),e,0)
        assert index==expected
        witnesses.append(dict(p=str(p),energy=str(e),negative_index=index))
    result=dict(rows=rows,uniform_lines=bound,witnesses=witnesses,
                maximum_twelfth_band=['3.380083','3.380084'],
                minimum_thirteenth_band=['3.412597','3.412598'])
    args.save.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))


if __name__=='__main__':
    main()
