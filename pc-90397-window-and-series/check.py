"""PC-90397. Requires Python 3 with python-flint 0.8.0.
Input enclosure from the Brouwer certificate in DTitovAI issue 3654.
This script propagates that entire box, without solving for the root again.
"""
from flint import arb as R, ctx
ctx.prec = 144
pi = R.pi()
def box(s):
    return R(s)*R(1,'1e-11')
gap=[R(1)]+[box(s) for s in ('8.516081535897627','3.917158973666764',
                               '392.4394967144879','113.06757860244585',
                               '576.088620722097')]
K=box('16.84418021662405')
h=gap[0]+gap[1]
H=K
L=R(0)
U=R(0)
for i,j in enumerate([-2,-1,2,-3,-1,-2,1]):
    if i==2:
        continue
    x=sum(gap[min(i,2):max(i,2)],R(0))
    H*=x**(R(j)/4)
    if i>2:
        x=-x
    L+=R(j)/(4*x)
    U+=R(j)/(4*x*x)
c=(3/(2*H))**(R(2)/3)
p=2*L/5
q=(L**2-U)/7-L**2/25
A=-p*c
B=(2*p*p-q)*c*c
C=B-A*A
r=c/h
a1=r/pi
a2=(r*A-r*r/2)/pi
a3=(r*B-r*r*A+r**3/3)/pi
beta=R('.25').gamma()*R('1.5').gamma()/R('1.75').gamma()
b=(4/(3*R(2).sqrt()*beta))**(R(2)/3)
u=pi*b*b*a1**2
v=pi*b**4*(6*a2*a2/5+24*a1*a3/5+a1*a1*C)
print("b",b)
print("a1, a2, a3",a1,a2,a3)
print("C",C)
print("D coefficients",u,v)
print("B coefficients",pi*u/2,pi*v/2)

Hup=K
for i,j in enumerate([-2,-1,2,-3,-1,-2,1]):
    if i!=5:
        Hup*=sum(gap[min(i,5):max(i,5)],R(0))**(R(j)/4)
top=1/(4*pi*sum(gap[:5])*Hup**2)
def test(flag):
    if not flag:
        raise ArithmeticError("comparison not certified")
def interval(value,l,r):
    test(R(l)<value and value<R(r))
print("upper first",top)
test(a1>R(".2699") and a3>0 and top<R(".0631") and top>0)
interval(u,".0398846758",".0398846760")
interval(v,".0076604454",".0076604456")
interval(pi*u/2,".0626507022",".0626507024")
interval(pi*v/2,".0120329995",".0120330000")
d=R(7)/24
t=d**(R(4)/3)
q=(d/R(2).sqrt())**(R(4)/3)
low=(R('.2699')*(1-2*q**2/(1-q)))**2/(R(2)**(R(2)/3)*pi*(R(2)/3))
Lup=sum(R(j)/4/(sum(gap[min(i,5):max(i,5)],R(0))*(1 if i<5 else -1))
        for i,j in enumerate([-2,-1,2,-3,-1,-2,1]) if i!=5)
ratio=-(2*Lup/3+1/(2*sum(gap[:5])))/(4*Hup**2)
print("upper second / first",ratio)
test(abs(ratio)<R('.22'))
V=(2*(R(3)/5)**2+t/2)**2
X=t*V
test(X<1)
cost=pi*R(".0631")**2*V*((1+4*X+X**2)/(1-X)**4-(8-2*R(".22")**2)*X)/(1-X)
print("gain lower, cost upper, gap after factoring d^(4/3)",low,cost,low-cost)
test(low-cost>R(".004"))
