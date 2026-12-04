"""Sharp CTEM coherent onset and the exact best allowed finite checker cover."""
from fractions import Fraction as F
from pathlib import Path
import json

T=10**12
LIMIT=32
D=4*T*T


def farthest(bound):
    """Farthest reachable damping x, encoded exactly in ticks after each cut."""
    x=T
    cuts=[x]
    tests=[]
    for _ in range(LIMIT):
        stat=T*bound/10
        hopf=T*(bound/2-1-F(9*T,T+x))
        reach=max(stat,hopf)
        new=min(3*T,reach.numerator//reach.denominator)
        if new<=x:
            return cuts,tests
        cuts.append(new)
        tests.append('stationary' if stat>=hopf else 'hurwitz')
        x=new
        if x==3*T:
            break
    return cuts,tests


def score(cuts,tests):
    out=[]
    for low,high,k in zip(cuts,cuts[1:],tests):
        x,y=F(low,T),F(high,T)
        out.append(10*y if k=='stationary' else 2*(1+y)+18/(1+x))
    return max(out)


def decimal(tick):
    a,b=divmod(tick,T)
    return (str(a)+'.'+f'{b:012d}').rstrip('0').rstrip('.')


def main():
    lo,hi=F(25,2),F(13)
    assert farthest(lo)[0][-1]<3*T and farthest(hi)[0][-1]==3*T
    while hi-lo>=F(1,2*D**2):
        mid=(hi+lo)/2
        if farthest(mid)[0][-1]==3*T:
            hi=mid
        else:
            lo=mid
    cuts,tests=farthest(hi)
    bound=score(cuts,tests)
    assert lo<bound<=hi
    # Any distinct score, being an allowed cell endpoint, differs by at least 1/D².
    lesser=bound-F(1,D**2)
    before,_=farthest(lesser)
    assert before[-1]<3*T
    print('exact discrete optimum',bound,'decimal',float(bound),'cells',len(tests))
    print('maximum final damping tick at separated lower target',before[-1],'out of',3*T)
    print('sharp physical threshold',F(25,2),'at x=5/4 or 3, y=3')
    sub=Path(__file__).parent/'submission'
    sub.mkdir(exist_ok=True)
    output={'damping_ratio':[decimal(k) for k in cuts],'detuning_ratio':['1','3'],
            'tests':[[s] for s in tests]}
    (sub/'certificate.json').write_text(json.dumps(output,indent=2)+'\n')
    return bound


if __name__=='__main__':
    main()
