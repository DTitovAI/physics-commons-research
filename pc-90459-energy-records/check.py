"""Exact checks for the two-sheet argument. Python 3 standard library only."""
from math import isqrt
from fractions import Fraction as F
from random import Random
from collections import defaultdict

# (a + b phi)/D with phi^2 = 1+phi and common denominator D.
D = 2*1009
class Z:
    def __init__(self,a,b=0):
        self.a,self.b=a,b
    def __add__(self,x):
        return Z(self.a+x.a,self.b+x.b)
    def __sub__(self,x):
        return Z(self.a-x.a,self.b-x.b)
    def __mul__(self,k):
        return Z(k*self.a,k*self.b)
    def __eq__(self,x):
        return self.a==x.a and self.b==x.b
    def floor(self):
        a,b=self.a,self.b
        t=isqrt(5*b*b)
        return (2*a+b+(t if b>=0 else -1-t))//(2*D)
    def __lt__(self,x):
        return (self-x).floor()<0
    def __abs__(self):
        return self*(-1) if self.floor()<0 else self
    def cell(self,sheet):
        return (Z(self.b-self.a,self.a) if sheet else self).floor()
one,phi=Z(D),Z(0,D)
ls=[one,phi]

def step(x,s,r):
    return x+s-ls[r]*(2*x.cell(r)+1)

def clearance(x,r):
    return ls[r]*(x.cell(r)+1)-x

def gap_list(points):
    out=[None]*len(points)
    for r in (0,1):
        idx=sorted(range(r,len(points),2),key=points.__getitem__)
        for i,j in zip(idx,idx[1:]):
            assert points[i]<points[j]
            out[i]=min(one,points[j]-points[i])
        out[idx[-1]]=one
    return out

def trial(z,m,periods):
    # z is the initial even coordinate, velocity index zero, d=m/1009.
    s=Z(1009-2*m,2*m-1009)
    xs=[z]
    X=z*2-one
    vel=4*m  # representative velocity multiplied by D
    for _ in range(periods):
        for r in (0,1):
            leg_end=1-r
            free=X+Z(-vel,vel)
            a=((free+ls[leg_end]).cell(leg_end))//2
            X=free-ls[leg_end]*(2*a)
            assert abs(X)<ls[leg_end]
            vel-=2*D*a*(1-2*r)
            assert xs[-1]!=ls[r]*xs[-1].cell(r)
            xs.append(step(xs[-1],s,r))
        assert (vel-4*m)%(2*D)==0
        index=(vel-4*m)//(2*D)
        assert xs[-1]*2==one*(2*index+1)+X
        assert index==xs[-1].floor()
    order=sorted(range(0,len(xs),2),key=xs.__getitem__)
    dist,a,c=min(((xs[j]-xs[i],min(i,j),max(i,j))
                  for i,j in zip(order,order[1:])),key=lambda v:v[0])
    points=xs[a:c]
    assert Z(0)<dist
    gaps=gap_list(points)
    target=points[:]
    target[0]=xs[c]
    tgt_gaps=gap_list(target)
    assert sum(v!=w for v,w in zip(gaps,tgt_gaps))<=2
    assert all(not dist<abs(v-w) for v,w in zip(gaps,tgt_gaps))
    inc=dec=0
    for i,x in enumerate(points):
        r=i%2
        j=(i+1)%len(points)
        assert step(x,s,r)==target[j]
        forward=clearance(x,r)
        inverse=clearance(target[j]-s,r)
        assert forward==inverse
        if gaps[i]<tgt_gaps[j]:
            assert forward<gaps[i]
            inc+=1
        if tgt_gaps[j]<gaps[i]:
            assert inverse<tgt_gaps[j]
            dec+=1
    return inc,dec,len(points),int(xs[c]<xs[a])

rng=Random(90459)
rows=[trial(Z(rng.randrange(1,D)),rng.randrange(1,1009),384) for _ in range(48)]
totals=list(map(sum,zip(*rows)))
assert totals[0]>0 and totals[1]>0 and 0<totals[3]<len(rows)
print("golden ratio: 48 trajectories x 384 periods, direct leg and sheet agreement")
print("gap increases, decreases, cyclic steps, negative closing displacements:",*totals)

# Exact rational terminal connections. Use a nonintegral rational b and
# manufacture a clearance e/2 before the rightward replacement.
lengths=(F(1),F(13,8))
e,h=F(1,10**6),F(1,100)
intervals=defaultdict(list)
lengths_seen=set()
for r0 in (0,1):
    for p0 in range(-4,5):
        p=lengths[1-r0]*p0
        for num in range(-74,75):
            s0=F(num,240)
            z=s0+p
            base=[]
            word=[]
            for k in range(25):
                r=(r0+k)%2
                l=lengths[r]
                j=z//l
                if any(abs(z-w)<2*h for w in base[r::2]):
                    break
                if z==j*l:
                    q=z
                    s=s0-e/(2*(k+1))
                    end=s+h/(16*(k+1))
                    for t in (s,end):
                        y=t+p+3*e
                        path=[y]
                        for m,i in enumerate(word):
                            a=lengths[(r0+m)%2]
                            assert i*a<y<(i+1)*a
                            y=y+t-(2*i+1)*a
                            path.append(y)
                        assert abs(y-q)<h/8
                        assert all(abs(path[i]-path[j])>h/2
                                   for i in range(k+1) for j in range(i+2,k+1,2))
                    intervals[(r0,p,r,q)].append((s,end,k))
                    lengths_seen.add(k)
                    break
                if (j+1)*l-z<2*h or z-j*l<2*h:
                    break
                base.append(z)
                word.append(j)
                z=z+s0-l*(2*j+1)
for data in intervals.values():
    data.sort()
    assert all(a[1]<b[0] for a,b in zip(data,data[1:]))
assert 0 in lengths_seen and max(lengths_seen)>=8
assert any(len({v[2] for v in d})>=2 for d in intervals.values())
print("rational b: one-sided interval checks",sum(map(len,intervals.values())),
      "cut pairs",len(intervals),"lengths",sorted(lengths_seen))
print("Finite checks only. No record exponent is inferred from samples.")
