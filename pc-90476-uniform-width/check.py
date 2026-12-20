"""PC-90476. Finite rational certificate for Section 6. No frequency cutoff."""
from fractions import Fraction as F
from math import factorial
if not __debug__:
    raise RuntimeError("Assertions required")

def atan_bounds(x):
    # alternating at |x|<1, 20 terms
    p = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(20))
    return p, p+x**41/41

la,ua = atan_bounds(F(1,5))
lb,ub = atan_bounds(F(1,239))
# Machin's identity
pi = F('3.141592653589793')
assert pi < 16*la-4*ub < 16*ua-4*lb < pi+F('1e-15')
a = pi/2
assert 2*F('1.571')**22/factorial(22)+F('1e-15') < F('1e-12')
assert F('.273') < 4/(pi+F('1e-15'))-1 < 4/pi-1 < F('.274')
assert F('.137') * F('1.571')**2 * 4 / (6*625-4*F('1.571')**2) < F('.00037')

def approx_log(x):
    if x < 1:
        return -approx_log(1/x)
    z = (x-1)/(x+1)
    z2 = z*z
    # pow series for 2 atanh z, rounded down once at the end
    p = F(0)
    for j in range(159,-1,-1):
        p = F(1,2*j+1)+z2*p
    assert 2*z**321/(321*(1-z2)) < F('1e-15')
    return F((2*z*p*10**16).__floor__(),10**16)

def harmonic(k):
    return sum(F(1,j) for j in range(1,k+1))
h = {i:F((-1)**(i//2),factorial(i))*a**i for i in range(1,22)}
def norm(poly):
    return sum(c/(i+1) for i,c in poly.items())
assert sum(abs(c) for c in h.values()) < 4
def left(t):
    if not t:
        return F(0)
    l = approx_log(t)
    return sum(c*t**(i+1)*(harmonic(i+1)-l)/(i+1) for i,c in h.items())
endpoint = sum(c/(i+1)**2 for i,c in h.items())
def G(t):
    return (left(t)+left(1-t)-endpoint)/2
def logmom(i,j):
    p = i+j+2
    return ((harmonic(i+1)+F(1,p))/(i+1)+(harmonic(j+1)+F(1,p))/(j+1))/p
def J(poly):
    return (sum(u*v*logmom(i,j) for i,u in h.items()
                 for j,v in poly.items())-endpoint*norm(poly))/2
# Polynomial and log errors <1e-10, allocated 1e-9.
e = F('1e-9')
b = F('.00037')
I,U = J({0:F(1)}),J(h)
assert F('.1024') < I-b-e and I+b+e < F('.1035')
assert F('.034') < U-b*F('.274')-e and U+b*F('.274')+e < F('.035')
assert G(F(1,2))+b+e < F('.165')
samples = [G(F(i,16)) for i in range(1,5)]
bounds = list(map(F,['.028','.058','.087','.113']))
assert all(x-b-e > y for x,y in zip(samples,bounds))
print('Certified integrated grid profile: M < .165, .1024 < I < .1035, .034 < U < .035')
print('Lower samples at 1/16 through 4/16: .028 .058 .087 .113')
z=F(24,25)
assert sum(F(1,i*i) for i in range(2,21))+F(1,21)>F('.64')
assert 2*approx_log(F(7))>F('3.8918')
assert F('.273')**2/2*(F('3.8918')-2*z+F(2,3)*z**3*F('.64'))>F('.0875')
assert F('.273')**2*z**2/4>F('.017')
assert F('.274')/8*(F('1.571')-F(1,2))<F('.037')
assert F('1.57')*F('.1364')>F('.214')
assert F('1.571')*F('.1385')<F('.218')
assert F('.017')+F('1.57')*F('.1024')+F('.57')*F('.034')+F('.0875')>F('.2845')
print('Certified integrated slopes and intercepts: .017 < beta < .037, S > .0875, K+S > .2845')
tau=F(3,8)
amax=F('1.571')
x=amax*tau
coslo=1-x*x/2+x**4/24-x**6/720
assert F('.66')*(1-1/amax)<F('.24')
assert F('.66')*(1-tau-coslo/amax)<F('.064')
assert F('.0875')-F('.037')*tau>F('.064')
assert F('.0875')-F('.037')>0
assert F('.240')+tau*(F('.33')-F('.214'))==F('.2835')
assert F('.218')-2*bounds[-1]<0
assert sum(F('.218')-2*y for y in [F(0)]+bounds[:3])/16<F('.033')
assert F('.218')-2*F('.1024')<F('.033')
assert max(F('.2835'), F('.24')+F('.033'), F('.035')+F('.218'))<F('.2845')
print('All tail and excursion allowances fit. Sufficient width d <= 1/25.')

# An independent endpoint test, separate from the certificate.
# Times are in eighths of a pulse. Each grid step has 25*8 ticks.
from collections import Counter
from itertools import combinations_with_replacement
from random import Random
if not __debug__:raise RuntimeError("assertions required")
counts=Counter()
def run(X,k,tie):
 n=len(X)
 L=200*n
 D=k*200+8
 ev=sorted([(x,1) for x in X]+[((x+D)%L,-1) for x in X],key=lambda p:(p[0],p[1]*tie))
 level=sum(x+D>=L for x in X)-k
 a=level
 walk=[]
 for t,v in ev:
    old=level
    level+=v
    walk.append((t,old,level))
 assert level==a
 idx=next(i for i,(t,b,c) in enumerate(walk) if b==0 and c==1)
 walk=walk[idx:]+[(x+L,b,c) for x,b,c in walk[:idx]]
 highs=[]
 ups=[]
 dns=[]
 pos=[];neg=[]
 for i,(t,b,c) in enumerate(walk):
    if (b,c)==(0,1):x=t
    elif (b,c)==(1,0):highs.append((x,t))
    elif c>b and b>=1:pos.append(t)
    elif b>c and c>=1:ups.append((pos.pop(),t))
    elif c<b and b<=0:neg.append(t)
    elif c>b and b<=0:dns.append((neg.pop(),t))
    else:raise AssertionError
 assert not pos and not neg
 lows=[(v,highs[(j+1)%len(highs)][0]+(L if j+1==len(highs) else 0)) for j,(u,v) in enumerate(highs)]
 gaps=[(u,v) for u,v in lows if v-u>=3]
 holes=[(u,v) for u,v in lows if v-u<3]
 assert gaps
 blocks=[(v,gaps[(j+1)%len(gaps)][0]+(L if j+1==len(gaps) else 0)) for j,(u,v) in enumerate(gaps)]
 assert len(ups)+len(dns)+len(holes)+len(blocks)==n
 A=lambda pairs:sum(v-u for u,v in pairs)
 assert A(blocks)+A(gaps)==L
 assert A(blocks)+A(ups)-A(dns)-A(holes)==8*n
 # Directly check the representation on every interval between consecutive events.
 for i,(t,b,c) in enumerate(walk):
    end=walk[i+1][0] if i+1<len(walk) else walk[0][0]+L
    if end==t:continue
    w=sum(((t-x)%L)<D for x in X)-k
    occ=lambda pairs:sum((t-y)%L<z-y for y,z in pairs)
    assert w==c==occ(blocks)+occ(ups)-occ(dns)-occ(holes)
 def belongs(pair,zone):
    u,v=pair
    return any((u-y)%L+v-u<=z-y for y,z in zone)
 assert all(belongs(q,blocks) for q in ups+holes)
 assert all(belongs(q,blocks) or belongs(q,gaps) for q in dns)
 counts['tests']+=1
 counts['coincident starts']+=len(set(X))<n
 counts['end equals start']+=any((x+D)%L in X for x in X)
 counts['merged short low']+=bool(holes)
 counts['extra positive']+=bool(ups)
 counts['extra negative']+=bool(dns)
 counts['positive pair in short high']+=any(belongs(q,[(u,v)]) for (u,v) in blocks if v-u<8 for q in ups)
 counts['retained low shorter than pulse']+=any(v-u<8 for u,v in gaps)
for n in (2,3,4):
 xs=[t*200+i for t in range(n) for i in (0,1,4,6,8,10,11,13,16,24)]
 for a in combinations_with_replacement(xs,n-1):
    for k in range(1,n):
        for tie in (-1,1):run((0,)+a,k,tie)
r=Random(117)
for _ in range(3000):
 n=r.randrange(5,14)
 X=tuple((200*i+r.randrange(-15,16))%(200*n) for i in range(n))
 k=r.randrange(1,n)
 for tie in (-1,1):run(X,k,tie)
for k,v in counts.items():
 assert v>0,k
 print(k,v)
