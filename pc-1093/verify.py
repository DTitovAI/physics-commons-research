"""Check the constants and the two root certificates with rational arithmetic."""
from fractions import Fraction as F

w=F(1,10**6)
E=4-w**3/6
G2=E-1-7*w/32
d=F(1,32)
c2=F(1,32)
assert 1<E<4 and 4-E==F(1,6*10**18)
assert F(299,100)<G2<3 and (3-G2)<w
assert F(22,7)**2/2<5 and F(22,7)/4<E # pi < 22/7
assert 5*w+2*w+w*w/2<8*w<F(1,2)
# Smallest admissible j for each sector. For m>=2, m^2 G^2 - |m| G
# and m^2 G^2 increase. For positive denominators all j-bounds
# increase with j. The single negative denominator is tested separately.
assert E-1>2
for m,j in [(0,3),(1,2),(2,1)]:
    a=m*m*G2+j*j-E
    assert a>=2 and 2*a>=j*j and a*a>=m*m*G2
assert F(1,4)-F(7,32)==d
assert F(1,6)+F(1,3)==F(1,2)
assert c2/d==1
assert F(1,4)*F(16,15)<1 # integral bound for sin(2s)^2-4s^2
assert F(1,4)*(1+F(8,6))/4<1 # bound on c remainder, discarding 1/sqrt(2)
# Complement contribution after inner scaling.
assert F(10,3)<4 and F(1,4)<F(1,3)
# Inner contour: x*=1/sqrt(2), radius x*/2, last pivot x^2-1/2.
xi2=F(1,2)
ximax2=F(9,4)*xi2
assert ximax2*w<1 and 4*G2*ximax2<16
assert (ximax2+F(1,12))*w**2<w
assert w*w<w
pivot=3*xi2/4
assert pivot==F(3,8)
ratio=F(17,3)
assert c2/d**2<ratio**2
assert 1/d+ratio*(ratio+1)/pivot<140
assert (ratio+1)/pivot<140
inner=140*(4*F(1,1000)+15*w)
assert inner<1 and F(1,1000)**2==w
print('Strict cutoff deficit',4-E,'inner norm product <=',inner,'< 1')
# Outer contour: y*=1/(64 sqrt(3)); last entry excluded everywhere.
yo2=F(1,64**2*3)
assert F(9,4)*yo2<F(1,64)**2
assert ximax2*w<yo2/4
assert yo2/4==F(1,49152)
assert w/2+w**3+F(10,3)*w**2<w
assert yo2/4-w>F(1,52000)
assert c2<F(18,100)**2
assert F(18,100)+w**2+4*w<F(1,4)
assert 2*w/64+w/4096+w*w/12+8*w<12*w
assert 2*52000*F(1,4)**2==6500
assert 12*yo2==d*d
assert (1+1)/d*2==128
outer=128*(6500+12)*w
assert outer<1
print('Outer norm product <=',outer,'< 1. Disks disjoint and positive.')
# Pivot signs at the two real endpoints. Outer linear branches use y/y*.
for alpha,neginner,negouter in [(F(1,2),1,0),(F(3,2),0,1)]:
    assert int(F(1,2)+alpha**2*xi2-c2/d<0)==neginner
    assert int(d-alpha*d<0)+int(d+alpha*d<0)==negouter
print('Inertias: inner 1 -> 0, outer 0 -> 1. Reference: one mode per direction.')
