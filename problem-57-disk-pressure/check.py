"""Deterministic illustrations and attempted falsifications. Python 3, standard library."""
import math as m
from random import Random
from cmath import exp

rng=Random(571206)
a=m.sqrt(3)/2
eps=1.e-5
slope=(m.tan(m.pi/6)-m.pi/6/m.cos(m.pi/6)**2)/4
def dot(x,y):
    return (x.conjugate()*y).real
def det(x,y):
    return (x.conjugate()*y).imag

def clip(poly,v):
    b=dot(v,v)/2
    out=[]
    for x,y in zip(poly,poly[1:]+poly[:1]):
        p=dot(x,v)-b
        q=dot(y,v)-b
        if p<=0:out.append(x)
        if p*q<0:out.append(x+p/(p-q)*(y-x))
    return out

def run(tag,nx,ny,scale,jitter,holes,square=False):
    w,h=nx*scale,ny*scale*(1 if square else a)
    pts=[scale*(i+(0 if square else j%2*.5)+1j*j*(1 if square else a))+
         jitter*exp(2j*m.pi*rng.random()) for j in range(ny) for i in range(nx)
         if (i,j) not in holes]
    data=[]
    for i,x in enumerate(pts):
        vs=[]
        for j,y in enumerate(pts):
            v=y-x
            v=v.real-w*round(v.real/w)+1j*(v.imag-h*round(v.imag/h))
            if i!=j:
                assert abs(v)>=1-1e-10
                vs.append((j,v))
        # No other image can cut any of the resulting small cells.
        poly=[complex(u,t) for u,t in ((-2,-2),(2,-2),(2,2),(-2,2))]
        for j,v in sorted(vs,key=lambda t:abs(t[1])):
            if abs(v)<4:poly=clip(poly,v)
        assert max(map(abs,poly))<min(w/4,h/4,1.95)
        edges=[]
        area=0
        for x,y in zip(poly,poly[1:]+poly[:1]):
            area+=det(x,y)/2
            if abs(x-y)<1.e-11:continue
            center=(x+y)/2
            j,v=min(vs,key=lambda t:abs(dot(t[1],center-t[1]/2)))
            assert abs(dot(v,center-v/2))<1.e-9
            edges.append((j,v,abs(y-x)))
        k=len(edges)
        assert sum(t[2] for t in edges)<=4*area+1.e-8
        d=area-a-slope*(k-6)
        assert d>=-1.e-10
        Q=0j
        if d<eps:
            assert k==6 and max(map(abs,poly))<.61
            assert max(abs(v) for j,v,l in edges)<=1+10*d+1.e-9
            Q=sum((v/abs(v))**6 for j,v,l in edges)/6
            valid=False
            for (_,v,_),(_,z,_) in zip(edges,edges[1:]+edges[:1]):
                ang=m.atan2(det(v,z),dot(v,z))
                assert -25*d-1.e-9<=ang-m.pi/3<=125*d+1.e-9
                if max(v.real,z.real)<-.4 and det(v,z)>=.5*abs(v*z):
                    valid=True
            assert valid
        data.append((area,d,Q,edges))
    D=w*h-a*len(pts)
    assert abs(sum(t[0] for t in data)-w*h)<1.e-7
    assert sum(t[1] for t in data)<=D+1.e-7
    assert sum(len(t[3]) for t in data)<=6*len(pts)
    TV=sum(l*abs(q-data[j][2])/2 for _,_,q,ee in data for j,_,l in ee)
    print('%-14s N=%d good=%d D=%.9f jumps=%.9f'%(tag,len(pts),
           sum(t[1]<eps for t in data),D,TV))
    return data

def test_motion():
    # Recover triangular labels from a rotated, translated mesh with small errors.
    for side in (5,17,41):
        rows=[]
        scale=1+1.e-6
        P=exp(1.619j)
        for j in range(side):
            for i in range(side):
                v=i+j*exp(1j*m.pi/3)
                rows.append((v,P*(scale*v+4.e-7*exp(2j*m.pi*rng.random()))+2.7-.57j))
        mv,mx=(sum(k)/len(k) for k in zip(*rows))
        r=sum((v-mv).conjugate()*(x-mx) for v,x in rows)
        r/=abs(r)
        err=sum(abs((x-mx)-r*(v-mv))**2 for v,x in rows)**.5
        assert err<side**2*1.e-6
        print('side=%d known mesh fit L2=%.9f'%(side,err))

if __name__=='__main__':
    if not __debug__: raise SystemExit('enable assertions')
    run('triangular',10,10,1.,0.,set())
    run('perturbed',10,10,1+1.e-6,4.e-7,set())
    run('vacancies',10,10,1+1.e-6,4.e-7,{(1,2),(4,6)})
    run('dense defects',10,10,1.04,.019,{(3,6)})
    run('square ties',10,10,1.,0.,set(),True)
    test_motion()
