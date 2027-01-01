"""Rational certificates for the local geometry and the counting constant."""
from fractions import Fraction as F
from itertools import product
L=F(17320508,10**7)
U=F(17320509,10**7)
assert L**2 < 3 < U**2
hhi=F('1.56975')
assert hhi*hhi > 2*U-1
assert hhi+U/296 < F('1.576')
assert (F('.054')/(1+2/U)) < F('.026')
assert F('.054')**2+F('.026')**2 < F('.06')**2
assert (1-F('.06')**2)*F(8,3) > F('1.630')**2
assert 1-F('.06')**2 > (1-F('.061')**2/2)**2
assert F('.054')+6*F('.061')+F(18,296)<F('1.63')
assert F(8,3)>F('1.63')**2 and F(8,3)<F('1.633')**2
# A contact hexagon gives the exact comparison |d|^2=2 sqrt(3).
# For the second ring in the next layer use a strict rational margin.
margin=8+2*L-2*F('1.633')*hhi-4/L-4
assert margin>0
assert 12-F(8,3)>9
block=[]
contacts=[]
others=0
# Coordinates w=sqrt(2)(i,j,k). In-plane components are i-j and
# (i+j-2k)/sqrt(3). Layer number is (i+j+k)/2.
for i,j,k in product(range(-3,4),repeat=3):
    m=i+j+k
    w2=2*(i*i+j*j+k*k)
    if m%2 or not (0<w2<16):
        continue
    y=i+j-2*k
    if m<0 or m>=4:
        continue
    if m==0:
        if w2==4:
            assert abs(y) in (0,3)
            if abs(y)==3:
                contacts.append((i,j,k))
                assert k%3
        else:
            assert w2>=12
    elif m==2:
        if w2==4 or (w2==8 and abs(y)==4):
            block.append((i-j,y))
        elif w2==8:
            assert abs(y)==2
            others+=1
        else:
            assert w2==12
assert sorted(block)==[(-1,-1),(0,-4),(0,2),(1,-1)]
assert len(contacts)==4 and others==2
print("upper layer blockers (X,sqrt(3)Y):",sorted(block))
print("retained contact vectors, before sqrt(2) scaling:",contacts)
print("second-ring squared clearance >",int(margin*10000),"/ 10000")
# Row separation: in a fixed layer require k divisible by 3.
# Distinct replacements within distance 6 of each other.
cases=0
for i,j in product(range(-5,6),repeat=2):
    k=-i-j
    w2=2*(i*i+j*j+k*k)
    if k%3 or not (0<w2<=36):
        continue
    for a,b in product((-1,1),repeat=2):
        if k==0:
            assert (i-j)**2+(a-b)**2>=4
        else:
            assert L*abs(k)-abs(a-b)>2
        cases+=1
print("ordered local pair cases:",cases)
# Lower interval enclosure of the angular polygon area.
up=lambda r: 1/(1+4/r)
down=lambda r: 1/(1+2/r)
area=2*(up(L)+down(L))-(1+1/L)*up(U)**2-(1-1/U)*down(U)**2
assert area>F('1.29')
assert 1-F(3,300)==F('.99') and F('.99')**2>F('.98')
gain=2*F('1.29')*F('.054')**3*F('.98')/(9*F(22,7))
assert gain>F(14,10**6)
print("unit area >",int(area*10000),"/ 10000")
print("gain coefficient after rounding down:",gain)

# Independent area lower bound: integrate the normalized polygon by
# left and right slices on a rational grid, rounding both heights inward.
# y>=0 or -y>=0. For each strip the smaller half-width is at its far edge.
slices=2048
lo=F(0)
for j in range(1,slices+1):
    y=F(j,slices)
    if (1+4/L)*y<=1:
        lo+=2*(1-(1+1/L)*y)/slices
    if (1+2/L)*y<=1:
        lo+=2*(1-(1-1/U)*y)/slices
assert lo>F('1.29')
print("independent polygon lower sum >",int(10000*lo),"/ 10000")

print("PASS")
