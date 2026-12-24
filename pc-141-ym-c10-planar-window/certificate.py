"""All strict inequalities in the final eliminations use Fractions."""
from fractions import Fraction as F
import json
l,m,b,U = map(F,['.949','.9757','.9755','.9685'])
a,t,k,r,w = map(F,['.029','.027','.0054','.0029','.0052'])
z,eta = map(F,['.73','5.86'])
d = 1-l
assert l*(1-4*d)>F('.755')
assert (1-4*d)*(1-9*d)-2*d>F('.32')
assert 1-z*z<F('.47')
assert 6*(z+l)-9*(1-z*z)>eta
assert 1-24*a>0 and 1-8*t>0

G0 = (F(9,4)-6*a-8*t)*m+(96*m+8)*a*a+(96*m+48)*t*t
G = G0+(288*m+128)*k*k+(96*m+48)*(r*r+w*w)
G -= 2*(48*k*a*l+16*k*t*(l+F('.755')+F('.32'))+16*r*t*l+16*w*t*(l+F('.755')))
B = F('19.87')
assert 10*G<B
p = F('.235')
def h(x): return 1-x*x
def J(x): return x+p*h(x)/2
assert B*(1-4*p-F('.47')*p*p)>2*p
upper = J(b)**2-B*h(b)
assert upper>0

w6,w8,wc = map(F,['.968','.961','.958'])
for n,c,v in [(6,8,w6),(8,14,w8),(8,11,wc)]:
    e=10*(6*n+2*c)
    assert v*v>F(e,e+n*n)
D = 4*(2*w8+2*m*w6+F(1,5)*(3*w6+3*m*m)+F(4,25)*m+F(1,125))+12*wc
Dmax = F('32.005')
assert D < Dmax
def Q(x):
    return x-10*(eta*(1-(l+b)*x+l*b)+(x-3*h(x)/2)**2/B)/(1+eta)
assert 1+10*(eta*(l+b)-8/B)/(1+eta)>16
R,cap=F('.347'),F('.384')
assert Q(U)<cap
site=R**2-(4*U-2*R)*(cap-R)
assert site>0
assert 8*(4*U-R)<16*(Dmax+R)
bond=(4*U-R)**2-cap*(Dmax+R)
assert 4*l-R>0 and bond>0
assert (m-F('.9662')-(b-U))/(m-F('.9662'))==F(5,19)
print(json.dumps(dict(G=str(G),upper_gap=str(upper),cost=str(D),Q_U=str(Q(U)),
                      site_gap=str(site),bond_gap=str(bond),width=str(b-U))))
