"""Rigorous lower bounds for robust CZ, using python-flint real/complex balls.
No optimizer, pulse, network, or data other than the two coefficient tables.
"""
from pathlib import Path
from functools import lru_cache
from flint import arb, acb, ctx
import json
ctx.prec=160
J=18
ROOT=Path(__file__).resolve().parent

def need(ok):
    if not ok: raise ValueError('unproved inequality')
def R(x,d=1):
    need(type(x) is int)
    return arb(x)/d
def mul(a,b):
    return [sum(a[k]*b[j-k] for k in range(j+1)) for j in range(len(a))]

@lru_cache(None)
def rows(ideal,n,loc,kind='shift'):
    B=R(143187372 if ideal else 143187000,20000000)
    odd=kind=='odd'
    K=int(kind=='shift')
    x=arb(2).sqrt() if loc==-2 else arb(1) if loc==-1 else R(loc,10**7)
    need(x>=0 and 20<=n<=256)
    s=(x*x+K).sqrt()
    pi=arb.pi()
    # Entries of the Taylor jets of lambda and sin(B lambda) or cos(B x).
    if loc<0:
        lam=[s,x/s,K/(2*s**3),-K*x/(2*s**5)]
        _,d,e,f=lam
        a,b=(B*s).sin(),(B*s).cos()
        if odd: a,b=b,-a
        wave=[a,b*B*d,b*B*e-a*B**2*d**2/2,
              b*B*f-a*B**2*d*e-b*B**3*d**3/6]
    else:
        lam=[s]
        wave=[(B*x).cos() if odd else (B*s).sin()]
    num=mul(lam,wave)
    out=[[] for _ in num]
    for k in range(n+1):
        freq=(k+(R(1,2) if odd else 0))*pi/B
        den=x*x+K-freq*freq
        z=((-2 if odd else (2 if k else 1))*(-1)**k)/B
        for r,p in enumerate(num):
            u=p*z
            if r>0:u-=2*x*out[r-1][-1]
            if r>1:u-=out[r-2][-1]
            out[r].append(u/den)
    # Group Taylor coefficients of lambda^(2j+1) wave before absolute values.
    for j in range(J):
        p=2*j+1
        fac=2/B*(B/pi)**(p+1)*arb(p+1).zeta(n+1+(R(1,2) if odd else 0))
        for r,m in enumerate(num):out[r].append(fac*m)
        num=mul(num,[x*x+K,2*x,arb(1),arb(0)][:len(num)])
    # Cauchy on radius 1/4. At k>n all sample points are real.
    radius=((x+R(1,4))**2+K).sqrt()
    rho=radius*B/(pi*n)
    need(2*rho<1)
    rem=2/B*radius*(B/4).exp()*(B/pi)**2/n*rho**(2*J)/(1-rho*rho)
    return [(v,rem*4**r) for r,v in enumerate(out)]

def expansion(ideal,n,kind,terms):
    h=[acb(0) for _ in range(n+1+J)]
    tail=arb(0)
    for loc,cs in terms:
        rr=rows(ideal,n,loc,kind)
        need(len(rr)==len(cs))
        for c,(v,rem) in zip(cs,rr):
            if c==0:continue
            for k,b in enumerate(v):h[k]+=b*c
            tail+=rem*abs(c)
    return h,tail

def auxiliaries():
    # Frozen test coefficients in 10^-5 units.
    cases=[
    ('odd',10000,0,[-1314488,-277562,1191193,-180690,147705,25738,-8290,5200,-3472,2115],0,250),
    ('odd',-21115,-6584,[2896079,960756,-2972020,348738,126109,-25846,6881,-3962,2514,-1479],0,190),
    ('even',10000,0,[1365702,209263,-1441502,337535],15709,450),
    ('even',21009,-4851,[2846882,348230,-2844311,861789],15364,85)]
    for kind,r,s,coef,constant,limit in cases:
        odd=kind=='odd'
        m=[R(v,10**5) for v in coef]
        base=[-v for v in m]
        p=[R(r,10000),R(s,10000)]
        zero=[arb(0),arb(0)]
        terms=[(-1,base[:2]+(p if odd else zero)),(-2,base[2:4]+(zero if odd else p))]
        if odd:
            for k,q in zip([32,209,266,314,359,404],base[4:]):terms.append((k*100000,[q]))
        h,loss=expansion(False,80,kind,terms)
        if not odd:h[0]-=R(constant,10**5)
        loss+=sum(abs(c) for c in h)+sum(abs(c) for c in m[4:])
        loss+=(abs(m[0])+abs(m[2]))/10**5+(abs(m[1])+abs(m[3]))*2/10**8
        need(loss<R(limit,100))
        print('auxiliary',kind,r,loss,'<',limit/100)

def finite_error(j,angle,c,p,h,l):
    # Return an intercept and a slope for displacement of the true phase.
    H=26*abs(h)+62*abs(l)
    fee=(abs(c)+H)/10**10+2*abs(p)/10**8+abs(h)/10**10+52*abs(l)/10**8
    if j==1:
        t=-l/R(6584,10000)
        v=h+R(21115,10000)*t
        return fee+(190*abs(t)+250*abs(v))/10**7,arb(0)
    t=-l/R(4851,10000)
    v=h-R(21009,10000)*t
    f=(15364*t+15709*v)/10**5
    g=(2846882*t+1365702*v)/10**5
    w=-acb(0,-angle).exp()
    u=-w*w
    coeff=(c*u+u.conjugate()*(f+g*w)).imag
    fee+=2*H/10**8+((85*abs(t)+450*abs(v))/100+abs(coeff))/10**5
    return fee,(2*abs(c)+2*abs(f)+abs(g))/10**5

def node(raw,ideal):
    idx,n,ints,extra=raw
    need(type(n) is int and len(ints)==14)
    a=R(idx,10**11)
    b=[R(x,10**15) for x in ints]
    z=acb(b[12],-b[13])
    terms=[(0,[z])]
    margin=z.real
    slope=arb(0)
    jets=[]
    for j in [1,2]:
        x,y,d,e,h,l=b[6*j-6:6*j]
        w=-acb(0,-j*a).exp()
        c,p=acb(x,-y),acb(d,-e)
        jets.append([c,h,l])
        margin+=(c*w).real
        if not ideal:
            loss,u=finite_error(j,a,c,p,h,l)
            slope+=u
            margin-=loss
        terms.append((-j,[c,p,h*w.conjugate(),l*w.conjugate()]))
    for key,x,y in extra:
        need(type(key) is int and key>0)
        q=acb(R(x,10**15),R(y,10**15))
        margin-=abs(q)
        terms.append((key,[q]))
    H,rem=expansion(ideal,n,'shift',terms)
    B=R(143187372 if ideal else 143187000,20000000)
    need(B<8 and B**2/2<26 and B**3/6<62 and B<3*arb.pi())
    # First three sampling sites can be imaginary. exp(B) bounds each.
    margin-=rem+B.exp()*sum(abs(v) for v in H[:3])+sum(abs(v) for v in H[3:])
    return a,margin,slope,jets

def verify(ideal):
    name='exact' if ideal else 'finite'
    knots=[node(v,ideal) for v in json.loads((ROOT/(name+'.json')).read_text())]
    need(knots[0][0]==0 and knots[-1][0]>arb.pi())
    floor=R(1,10**8 if ideal else 10**6)
    records=[]
    for (a,m,k,u),(b,n,r,v) in zip(knots,knots[1:]):
        need(b>a)
        loss=arb(0)
        for j in [1,2]:
            D=j*(b-a)
            for s,t,K in zip(u[j-1],v[j-1],[1,26,62]):
                loss+=K*(D*abs(t-s)/4+D**2*abs(s).max(abs(t))/8)
        for gain,slope in [(m,k),(n,r)]:
            margin=gain-loss-(b-a)*slope
            need(margin>floor)
            records.append(margin)
    print(name,len(knots)-1,'phase intervals. Smallest endpoint margin after loss:',min(records,key=float))
    print('PASS: area >', '14.3187372' if ideal else '14.3187')
if __name__=='__main__':
    auxiliaries()
    verify(False)
    verify(True)
