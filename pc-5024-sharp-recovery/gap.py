"""Verify the earlier Gram pencil throughout its interval, then sharpen its gap."""
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from sympy import Rational
from sympy.polys.domains import QQ, QQ_I
from slab import reflectance, run

def gauss(real=0, imag=0):
    r,s=F(real),F(imag)
    return QQ_I.dtype(QQ(r.numerator,r.denominator),QQ(s.numerator,s.denominator))

def conj(z):
    return QQ_I.dtype(z.x,-z.y)

def square(z):
    return z.x*z.x+z.y*z.y

def gram_lower(cert):
    assert cert["cells"]==7 and len(cert["bernstein"])==2
    a=gauss(F(4,65)); q=gauss(F(63,65),F(16,65))
    s=conj(q)-q
    ranges=[F(*r) for r in cert["permittivity_interval"]]
    num,den,columns=[],[],[]
    for terms in cert["bernstein"]:
        cols=[]
        for term in terms:
            w=term["weight"]; assert type(w) is int and w>0
            col=[gauss(*v) for v in term["vector"]]
            assert len(col)==8
            cols.append((w,col))
        columns.append(cols)
        num.append(sum(w*square(z[0]-z[-1]) for w,z in cols))
        den.append(sum(w*square(z[-1]) for w,z in cols))
    assert all(x>0 for x in den)
    lower=min(n/d for n,d in zip(num,den))
    # For each row the unnormalized equality is quadratic or lower in the interpolation parameter.
    for t in [F(0),F(1,2),F(1)]:
        bval=(1-t)*ranges[0]+t*ranges[1]
        for j in range(7):
            residual=gauss()
            for wt,cols in zip((1-t,t),columns):
                for w,z in cols:
                    aa=(gauss(2)-a*gauss(1,F(1,20)))*z[j]
                    aa-=z[j-1] if j else q*z[0]+s*z[7]
                    aa-=z[j+1] if j<6 else q*z[6]
                    bb=aa-a*gauss(bval-1)*z[j]
                    residual+=gauss(wt*w)*aa*conj(bb)
            assert residual==gauss(),(t,j)
    return ranges,F(int(lower.numerator),int(lower.denominator))

def test(filename):
    data=filename.read_bytes()
    ranges,lower=gram_lower(json.loads(data))
    assert tuple(ranges)==(F(25897,5000),F(10359,2000))
    envelope=run()
    assert envelope["strictly_increasing_segments"]==7
    lo,hi=map(F,envelope["switches"][-1]["root_interval"])
    assert ranges[0]<lo<=hi<ranges[1] and envelope["maximizing_masks_in_order"][-1]==99
    n,d=reflectance(99)
    right=Rational(ranges[1].numerator,ranges[1].denominator)
    upper=n.eval(right)/d.eval(right)
    gap=F(int(lower.numerator),int(lower.denominator))-F(upper)
    assert gap*10**6>=205261 and gap*10**6<205262
    return {"input_sha256":sha256(data).hexdigest(),"point_checks":21,
            "guaranteed_gap_ppm":int(gap*10**6),"previous_registered_gap_ppm":204273,
            "physical_upper":str(upper),"relaxed_lower":str(lower),
            "exact_pencil_gap_floor":str(gap)}

if __name__=="__main__":
    print(json.dumps(test(Path(__file__).with_name("previous-certificate.json")),indent=2))
