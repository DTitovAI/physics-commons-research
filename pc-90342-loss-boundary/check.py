"""Rational constant checks and elementary diagnostics of the sufficient test."""
from fractions import Fraction as F
from math import factorial, comb
import numpy as np

pi_upper = F(22,7)
sqrt3_upper = F(17321,10000)
assert sqrt3_upper**2>3
assert 2*pi_upper <24*(2-sqrt3_upper)
assert 2*pi_upper<7 and 3+24*3*sqrt3_upper/6<24 and 24+24+7<56
assert F(9,10)/128 > F(1,144)
assert 192*1344==258048<2**18
assert F(48,2**18)<F(1,10)
assert 16*672==10752
assert (2*F(10752,10753)-1)**2>F(9,10)
assert 32*F(2,3)**16<F(1,4)
E6 = sum(F(6**j,factorial(j)) for j in range(12))
assert 32*F(5,4)/E6<F(1,4)
assert F(1,6)-F(2,100)>F(49,400)
print('Arc, shell, far-tail, qubit and trine constants passed with rational arithmetic.')

# E |y-y2| and slope constant by polynomial integration for small k.
for k in range(1,41):
    def tail(h):
        return k*sum(F((-1)**j*comb(h,j),j+1) for j in range(h+1))
    assert 2*(tail(k)-tail(2*k))==F(2*k*k,(k+1)*(2*k+1))>=F(1,3)
print('40 polynomial survival-integral checks passed.')

# Evaluate the comparison directly in cap coordinates. Never sample a rare cap
# by rejection. The three probes include exact vanishing on the first boundary.
rng = np.random.default_rng(90342)
def simulation(k,p,r,N=60000):
    tau = k*p/(1-p)
    delta = r/tau
    assert 0<delta<1
    t = rng.random(N)**(1./k)
    u = 1.-p
    x = 1.-u*t
    z = np.exp(2j*np.pi*rng.random(N))
    if k>1:
        z *= np.sqrt(-np.expm1(np.log(rng.random(N))/(k-1)))
    s = 1.-delta
    cross = 2*np.sqrt(s*delta*x*u*t)*z.real
    inside = u*(1.-t)-delta*(x-u*t*abs(z)**2)+cross>=0
    y = k*(1.-t)
    witness = [np.ones(N),y,np.abs(y+.9*np.sqrt(k)*z.real-.4),
               np.abs(y+.3*np.sqrt(k)*z.imag+k*abs(z)**2-1)]
    return [np.mean(q*inside)/np.mean(q) for q in witness],s
print('k p scaled_distance s largest sampled intersection ratio')
for k,p in [(1,.99992),(2,.999995),(256,.9995),(262144,.50001)]:
    for r in [.05,1.,3.]:
        R,s = simulation(k,p,r)
        assert max(R)<s+.002
        print(k,p,r,'%.9f %.6f'%(s,max(R)))
r,s=simulation(1,.51,.75*.51/.49)
assert r[0]>s+.02
print('Trine outside proven range. Constant-test sample %.6f > %.2f.'%(r[0],s))
print('This refutes the extended pair test only. No conclusion against joint measurability.')

# Drop the overlap correction to expose a normalization failure.
trine = np.array([[1.,0.],[-.5,3.**.5/2],[-.5,-3.**.5/2]])
x=(1+trine@(-trine[2]))/2
S=F(2,3)*int(sum(x>.6))
assert S==F(4,3)
print('Uncorrected live weight at one trine sample:',S,'> 1.')
print('Analytic inequalities, not sampling, establish the theorem.')

# Integrate the excerpted Gaussian updates without path simulation.
# With b=hn, X>cb, the integrals of 1 and X are exp(-cb) and (1+cb)exp(-cb).
# hN has a geometric law, so its accepted first moment is a differentiated sum.
from math import exp, expm1

def masses(h,p):
    c=(2*p-1)/(2-2*p)
    norm=-expm1(-h)
    r=exp(-h*(1+c))
    mass=norm/(-expm1(-h*(1+c)))
    B=mass*h*r/(-expm1(-h*(1+c)))
    yp=mass*(1-h/expm1(h))
    return np.array([mass+c*B+B/2,yp+B/2])/2

for p in (.5001,.51,.65,.75,.9,.99,.999):
    goal=2*(1-p)*np.array([(1+p)/2,(1-p)/2])
    err=[np.max(abs(masses(10.**(-j),p)-goal)) for j in (3,5,7,9)]
    assert err[-1]<1.e-9 and err[-1]<err[0]
    print('Gaussian cut p %.5f max error h=1e-3 %.5g h=1e-9 %.5g'%(p,err[0],err[-1]))
assert abs((1-F(3,4))-(1-(2*F(3,4)-1)))==F(1,4)
print('Replacing 2p-1 by p halves the limiting mass at p=3/4.')

# End-to-end simulation: tetrahedral, noncoplanar, four live labels.
def tetrahedron():
    n=160000
    dirs=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3.)
    rays=np.column_stack([np.sqrt((1+dirs[:,2])/2),
                           (dirs[:,0]+1j*dirs[:,1])/np.sqrt(2*(1+dirs[:,2]))])
    orth=np.column_stack([-rays[:,1].conj(),rays[:,0].conj()])
    h=.25
    p=.7
    iid=rng.integers(4,size=n)
    N=rng.geometric(-expm1(-h),size=n)-1
    x=rng.exponential(size=n)
    y=-np.log1p(rng.random(n)*expm1(-h))
    z=(np.sqrt(x)*np.exp(2j*np.pi*rng.random(n)))[:,None]*rays[iid]
    z+=(np.sqrt(y)*np.exp(2j*np.pi*rng.random(n)))[:,None]*orth[iid]
    for it in range(N.max()):
        rows=np.where(N>it)[0]
        q=orth[rng.integers(4,size=len(rows))]
        phase=np.sum(q.conj()*z[rows],axis=1)
        z[rows]+=q*(1j*np.sqrt(h)*rng.choice([-1,1],size=len(rows))*phase/abs(phase))[:,None]
    assert np.max(abs(np.sum(abs(z)**2,axis=1)-x-y-h*N))<1.e-10
    assert np.max(abs(z.T@z.conj()/n-np.eye(2)))<.016
    goal=masses(h,p)
    diffs=[]
    for i in range(4):
        Y=z[(iid==i)&(x/(x+h*N)>2*p-1)]
        matrix=Y.T@Y.conj()/n
        expected=.5*(goal[0]*np.outer(rays[i],rays[i].conj())+
                     goal[1]*np.outer(orth[i],orth[i].conj()))
        diffs.append(np.max(abs(matrix-expected)))
    print('Tetrahedron, 160000 paths, largest absolute matrix residual %.6g'%max(diffs))
    assert max(diffs)<.012
tetrahedron()
print('No claim of a formal proof from finite experiments.')
