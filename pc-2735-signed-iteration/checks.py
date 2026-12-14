"""Exact checks on margins and the two pinned numerical output tables."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
if not __debug__:
    raise RuntimeError('Enable assertions')
def data(f,cast):
    return [tuple(map(cast,s.split())) for s in Path(f).read_text().splitlines()]
a=F('0.66')
p=F(22,7)
z=F('1.13')
r=F('1.51')
assert r*r>1+z*z
assert 2*p*z*z/a+5*p*(3*z/2)**2+3*p*(1+z*z)<80
assert z*2*p+2*z*8*p+r*p*(2+2*p*z)<110
assert z*p+16+r*p<25 and 8+2*r*p<18
assert 25+18*20<400
assert F('0.07')*(F('10.4')+F('0.82')*F('4.85'))-F('.027')>F('.97')
assert (F('1.109')**2)*p*F('.02')/3<F('.027')
assert F('.07')*F('.82')>F('.057')
tau=F(1,2000000)
assert z*z*tau/2*p*(F('.02')+4*F('.08'))<F('.00000035')
assert 1/(1-2*tau)-1 < F('.0000011')
assert 1/(1-F('.667')*F('.02'))<F('1.014')
assert 110*tau*F('.08')+F('.00000035')<=F('.00000475')
for m,u,res in [(F('.525'),8,F('.486')),(F('.15'),8,F('.101')),(F('.97'),32,F('.33'))]:
    room=m-F('.00000475')-F('.0000011')*u
    assert room > F('1.014')*(res+80*tau)
    assert room > F('.01')*(u+F('.0000044'))+F(1,16000)
assert F('.057')-F('.0000011')*F('1.44')>max(F('.042')*F('1.014'),F('.01')*F('1.44')+F(1,16000))
u=F(1,2**53)
assert 5000*u/(1-5000*u)*6+F(1,10**290)<F(1,10**11)
assert 11*(2**9-1)*F(1,10**11)<F(1,10**6)
shapes=data('center.txt',F)
gaps=data('gaps.txt',int)
assert len(gaps)==len(shapes)==454
assert shapes[-1][0]==1
assert [i for i,v in reversed(gaps)]==list(range(454))
assert all(v>10000 for i,v in gaps)
assert gaps[-1][1]==485000000 and all(v==100000000 for i,v in gaps if 1<=i<16)
pi0=F('3.14159265358979')
pi1=F('3.14159265358980')
x,h,w=F(0),F(0),F(0)
for y,b,v in shapes:
    assert x<y and h<b and b+v<F('1.11')*pi0*y
    assert F('.001')*pi1*y<v<min(F('.08')*pi0*y,F('.02'),b)
    dx=(y-x)*pi1
    assert dx<F('.038')
    assert (1+((b-h)/((y-x)*pi0)+dx)**2)*dx**2/24 < F('.007')*(min(w,v) if w else v/4)
    x,h,w=y,b,v
assert F('1.6346')<h-w<h+w<F('1.6716')
lr=json.loads(Path('lean-report.json').read_text())
ls=Path('Iteration.lean').read_bytes()
assert lr['sha256']==sha256(ls).hexdigest() and not lr['exit_code'] and not (lr['stdout']+lr['stderr'])
assert ls.count(b'\ntheorem ')==9 and b'sorry' not in ls and b'axiom' not in ls
print('454 edges, 454 budgets. Exact rational margin checks passed. Nine auxiliary Lean lemmas matched the recorded source.')
