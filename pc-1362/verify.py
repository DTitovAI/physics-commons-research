"""Rigorous checks with rational arithmetic and outward-rounded dyadic intervals."""
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, factorial, isqrt

SCALE = 1 << 160


def ceil_div(a,b):
    return -((-a)//b)


class Interval:
    """Endpoints lo/SCALE and hi/SCALE. All arithmetic rounds outwards."""

    def __init__(self,lo,hi):
        assert lo <= hi
        self.lo,self.hi=lo,hi

    @staticmethod
    def of(value):
        if isinstance(value,Interval):
            return value
        value=Q(value)
        a,b=value.numerator*SCALE,value.denominator
        return Interval(a//b,ceil_div(a,b))

    def __add__(self,other):
        other=self.of(other)
        return Interval(self.lo+other.lo,self.hi+other.hi)

    __radd__=__add__

    def __neg__(self):
        return Interval(-self.hi,-self.lo)

    def __sub__(self,other):
        return self + (-self.of(other))

    def __rsub__(self,other):
        return self.of(other) + (-self)

    def __mul__(self,other):
        other=self.of(other)
        terms=[a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(terms)//SCALE,ceil_div(max(terms),SCALE))

    __rmul__=__mul__

    def __truediv__(self,other):
        other=self.of(other)
        if other.lo<=0<=other.hi:
            raise ZeroDivisionError("interval contains zero")
        reciprocal=Interval(SCALE*SCALE//other.hi,ceil_div(SCALE*SCALE,other.lo))
        return self*reciprocal

    def __pow__(self,exponent):
        assert isinstance(exponent,int) and exponent>=0
        out=self.of(1)
        for _ in range(exponent):
            out=out*self
        return out

    def sqrt(self):
        assert self.lo>=0
        a,b=self.lo*SCALE,self.hi*SCALE
        low,high=isqrt(a),isqrt(b)
        return Interval(low,high+(high*high!=b))

    def inside(self,l,r):
        return Q(l)<Q(self.lo,SCALE)<=Q(self.hi,SCALE)<Q(r)

    def display(self,digits=13):
        scale=10**digits
        def fmt(k):
            return ("-" if k<0 else "") + f"{abs(k)//scale}.{abs(k)%scale:0{digits}d}"
        return "["+fmt(self.lo*scale//SCALE)+", "+fmt(ceil_div(self.hi*scale,SCALE))+"]"


def entry_power(x,beta):
    if beta==Q(5,4):
        return x*x.sqrt().sqrt()
    if beta==Q(3,2):
        return x*x.sqrt()
    if beta.denominator==1:
        return x**int(beta)
    raise ValueError(beta)


def log_unit(y):
    # log y = 2 atanh((y-1)/(y+1)) with 1 <= y <= 2.
    assert SCALE<=y.lo<=y.hi<=2*SCALE
    z=(y-1)/(y+1)
    power=z
    square=z*z
    total=Interval.of(0)
    terms=40
    for j in range(terms):
        total+=power/(2*j+1)
        power=power*square
    tail=Interval.of(2*Q(1,3)**(2*terms+1)/((2*terms+1)*(1-Q(1,9))))
    return 2*total+Interval(0,tail.hi)


@lru_cache(maxsize=None)
def log_endpoint(t):
    y=Q(t,SCALE)
    assert y>0
    exponent=0
    while y<1:
        y*=2
        exponent-=1
    while y>2:
        y/=2
        exponent+=1
    return log_unit(Interval.of(y))+exponent*log_unit(Interval.of(2))


def log_interval(x):
    return Interval(log_endpoint(x.lo).lo,log_endpoint(x.hi).hi)


def bond_data(x,scale,beta):
    a=scale*((1+15*x)/16)
    b=scale*((1-x)/16)
    A,B=entry_power(a,beta),15*entry_power(b,beta)
    mass=A+B
    conditional_energy=-(A*log_interval(a)+B*log_interval(b))/mass
    return mass,conditional_energy


def microscopic_energy(beta):
    zero=Interval.of(0)
    edges=(((Interval.of(Q(1,30)).sqrt(),1),(zero,1)),
           ((zero,Q(13,3)),(Interval.of(Q(311,405)).sqrt(),1)))
    total=Interval.of(0)
    slope=Interval.of(0)
    for plus,minus in edges:
        U,E=bond_data(*plus,beta)
        V,F=bond_data(*minus,beta)
        total+=(U*E+V*F)/(U+V)/2
        slope+=(E-F)/4
    return total,slope


def weight_sum(x,scale,beta):
    heavy=scale*((1+15*x)/16)
    light=scale*((1-x)/16)
    return entry_power(heavy,beta)+15*entry_power(light,beta)


def preparation(beta):
    zero=Interval.of(0)
    Aplus=weight_sum(Interval.of(Q(1,30)).sqrt(),1,beta)
    Aminus=weight_sum(zero,1,beta)
    Bplus=weight_sum(zero,Q(13,3),beta)
    Bminus=weight_sum(Interval.of(Q(311,405)).sqrt(),1,beta)
    u=(Aplus-Aminus)/(Aplus+Aminus)
    v=(Bplus-Bminus)/(Bplus+Bminus)
    return (u+v)/2,u*v


def check_positive_density(s,p,q):
    constant=(1+p)*(s*(1+q*q)-q*(1+p))
    linear=2*(p*(1+q*q)-q*s*(1+p))
    assert (constant-linear).lo>0 and (constant+linear).lo>0


def walk_enclosure(t,s,p,gamma,order=48):
    # exp(gamma*t*T) applied to the initial hot-minus-warm difference.
    corr=[Interval.of(0)]
    for r in range(1,order+2):
        warm=(p**(r//2))*(s if r%2 else 1)
        corr.append((Q(5,16) if r==1 else 0)-warm)
    counts={1:1}
    result=Interval.of(0)
    for j in range(order+1):
        term=sum(n*corr[r] for r,n in counts.items())
        result+=term*((gamma*t)**j/factorial(j))
        following={}
        for r,n in counts.items():
            if r>1:
                following[r-1]=following.get(r-1,0)+n
            following[r+1]=following.get(r+1,0)+n
        counts=following
    z=2*gamma*t
    error=Interval.of(2*3**ceil(z)*z**(order+1)/factorial(order+1))
    return Interval(result.lo-error.hi,result.hi+error.hi)


if __name__=="__main__":
    q=Q(1,5)
    gamma=2*q/(1+q*q)
    assert 2-2*gamma==Q(16,13)
    assert (1+15*Q(1,30))==Q(3,2)
    assert Q(13,3)**2/(1+15*Q(311,405))==Q(3,2)
    assert Q(5,16)-q/(1-q)**2==0
    assert Q(5,16)-q*(1+4*q+q*q)/(1-q)**4==Q(-75,128)
    print("beta=1: d1(0)=9/80, M1=0, M3=-75/128. Common edge 16/13.")
    for beta in (Q(5,4),Q(3,2)):
        s,p=preparation(beta)
        initial=s-q
        moment=(2*p+s*(1+p))/((1-p)**2)-q/(1-q)**2
        if beta==Q(5,4):
            assert initial.inside("0.091","0.092") and moment.inside("0.021","0.022")
        else:
            assert initial.inside("0.062","0.063") and moment.inside("0.040","0.041")
            assert p.inside("0.030","0.032") and s.inside("0.261","0.263")
            assert (4*s*(1+p)-8*p).lo>0
            assert ((1+p)**2+4*p-4*s*(1+p)).lo>0
        check_positive_density(s,p,q)
        print(f"beta={beta}: d1(0) in {initial.display()}; M1 in {moment.display()}")
    s,p=preparation(Q(3,2))
    left,right=Q(540321,100000),Q(540322,100000)
    a,b=walk_enclosure(left,s,p,gamma),walk_enclosure(right,s,p,gamma)
    assert a.lo>0>b.hi
    print(f"at 5.40321: exp(2t) (d_hot-d_warm) in {a.display(15)}")
    print(f"at 5.40322: exp(2t) (d_hot-d_warm) in {b.display(15)}")
    print("The unique crossover lies strictly between these rational times.")
    bath,slope=microscopic_energy(Q(2))
    assert slope.inside("0.1234","0.1235")
    print(f"microscopic energy, coefficient of the visible-bond deviation in {slope.display()}")
    transients={}
    for beta,delta_bounds,transient_bounds in (
            (Q(1),("0.342","0.343"),("0.328","0.330")),
            (Q(5,4),("0.261","0.262"),("0.249","0.251")),
            (Q(3,2),("0.181","0.182"),("0.173","0.175"))):
        initial,_=microscopic_energy(beta)
        delta=initial-bath
        mean,_=preparation(beta)
        remainder=delta-slope*(mean-q)
        assert delta.inside(*delta_bounds) and remainder.inside(*transient_bounds)
        transients[beta]=remainder
        print(f"beta={beta}: energy excess in {delta.display()}; transient in {remainder.display()}")
    assert (Q(5,16)-s/(1+p)).lo>0  # rate 2 is on the positive side of the sign change
    extra=transients[Q(1)]-transients[Q(3,2)]
    left,right=Q(1008464,100000),Q(1008465,100000)
    a=slope*walk_enclosure(left,s,p,gamma,80)+extra
    b=slope*walk_enclosure(right,s,p,gamma,80)+extra
    assert a.lo>0>b.hi
    print(f"at 10.08464: exp(2t) (E_hot-E_warm) in {a.display(15)}")
    print(f"at 10.08465: exp(2t) (E_hot-E_warm) in {b.display(15)}")
    print("The full microscopic energy also has a unique crossover, strictly between 10.08464 and 10.08465.")
