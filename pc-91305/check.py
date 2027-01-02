"""Exact arithmetic checks for the estimates in sections 1-4. Standard library."""
from fractions import Fraction as F

def verify():
    # Crude rational upper and lower constants. 3.141 < pi < 3.142.
    lo, hi = F('3.141'), F('3.142')
    R, r, s = F('.63'), F('.39'), F('1.2')
    cx, cs = F('.739'), F('6.18')
    assert r**3 < 3/(16*hi) and F('.62')**3 < 3/(4*hi) < R**3
    assert F('.738')**3 < F(3,4)**3*3/hi and (cx*F(4,3))**3 > 3/lo
    assert cs**3 < 24*lo**2 and F('1.588')**3 > 4
    # chord rho^(4/3) <= 1+1.8(rho-1), maximal ratio at rho=16/9
    assert F('6.4')**3>4**4 and (1+F('1.8')*F(7,9))**3 < s**3*F(16,9)**4
    pref=F('.137')
    assert 2*F('.0310907')/(F('.738')*F('.62'))<pref
    # R q' < q, and upper bound for log(1+1/q)
    assert F('1.6382')*R/2+F('.49294')*R < F('7.5957')/2
    assert F('.624')**2<r
    q=2*F('.0310907')*F('7.5957')*F('.624')
    assert 1+1/q < 1+F('1.5')+F('1.5')**2/2+F('1.5')**3/6+F('1.5')**4/24+F('1.5')**5/120
    a=F('.214')
    assert 1+F('.22')*s*s+pref*R*(1+a*R)*F('1.5')+3*F('.96')**2/32 < F('1.6')
    assert pref*((1+2*a*R)*F('1.5')+2*(1+a*R))+F(3,16)<F('.8')
    assert pref*(3*a+4*(1+2*a*R)/r+6*(1+a*R)/r)+F(3,16)<5
    assert F('.44')*s+F(1,16)<F('.6')
    assert F('.44')+F(1,16)<F('.51')
    C=F('.51')
    b=cx*(R*F('.063')+s*C)/(3*cs)
    assert b<F('.027') and cx*C/cs**2<F('.011')
    print('uniform margins')
    for large in [False,True]:
        rad=F('1.6')+(0 if large else R*F('.8')+s*F('.6'))
        val=cx*F('1.588')*(4*rad+R**2*5+2*R*s*F('.063')+s**2*C)/9
        assert val<(F('1.30') if large else F('1.85'))
        B=F('1.35') if large else F('1.90')
        length=F('1.15') if large else 1
        assert val+F('.027')**2/F('.019')<B
        margin=F('.22')-B*(length/lo)**2
        assert margin>0
        print('L <=',length,'radial bound <',round(float(val)+.0001,4),'coercivity >',round(float(margin)-.0001,4))
    # Jet rank. Vary R directly. At a rising stripe take c=1 by rescaling s.
    # For e=(p,q), 5 rows on (value,x,y,z,xx,xy,xz).
    def determinant(m):
        if len(m)==1: return m[0][0]
        return sum((-1)**i*x*determinant([r[:i]+r[i+1:] for r in m[1:]]) for i,x in enumerate(m[0]) if x)
    for p in [-5,0,2]:
        for q in [-3,F(1,7),1]:
            mat=[[1,0,0,0,0],[0,1,0,0,0],[0,p,q,0,0],[0,0,0,q,0],[0,0,0,0,q]]
            assert determinant(mat)==q**3
    # Packing constants use e < 2.72.
    assert 2*hi*F('2.72') < 25
    D=2
    sq=2*F(5,2)+3-D
    bias=2*(F(5,2)-1)
    assert sq==2*bias==6 and sq/(sq+D)==F(3,4)
    assert F(7,9)-F(3,4)==F(1,36)
    print('jet minor, volume bound, risk exponent and exponent gap PASS')
if __name__=='__main__': verify()
