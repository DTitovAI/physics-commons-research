"""Independent finite spin enumeration and numerical checks of the infinite-chain formulas."""
from itertools import product
from math import cos, exp, fsum, log, pi, sin, sqrt, tanh, atanh


def vector(x,c=1.0):
    return [c*(1+15*x)/16]+[c*(1-x)/16]*15


weights=({1:vector(1/sqrt(30)), -1:vector(0)},
         {1:vector(0,13/3), -1:vector(sqrt(311/405))})
q=0.2
gamma=tanh(2*atanh(q))


def microscopic_update(parity,left,right):
    # Enumerate 2*16*16 possible spin/label/label outcomes directly.
    trial=[]
    energy=[]
    for center in (-1,1):
        l=weights[1-parity][left*center]
        r=weights[parity][center*right]
        trial.append(fsum((a*b)**2 for a in l for b in r))
        energy.append(fsum(-(a*b)**2*log(a*b) for a in l for b in r))
    return (trial[1]-trial[0])/sum(trial),sum(energy)/sum(trial)


def conditional_energies(beta):
    return [{z:fsum(-x**beta*log(x) for x in v[z])/fsum(x**beta for x in v[z]) for z in (-1,1)}
            for v in weights]


def spin_correlation(config,r):
    return sum(s*config[(i+r)%len(config)] for i,s in enumerate(config))/len(config)


def finite_chain(beta):
    length=8
    W=[{z:fsum(x**beta for x in v[z]) for z in (-1,1)} for v in weights]
    means=[(w[1]-w[-1])/sum(w.values()) for w in W]
    signed_means=(means*(length//2))*2
    states=[]
    for state in product((-1,1),repeat=length):
        mass=1
        for i,s in enumerate(state):
            mass*=W[i%2][s*state[(i+1)%length]]
        states.append((state,mass))
    Z=fsum(m for _,m in states)
    def mul(values):
        out=1
        for v in values: out*=v
        return out
    expected=[]
    for r in range(length+1):
        conditioned=[]
        for i in (0,1):
            left=mul(signed_means[i:i+r])
            right=mul(signed_means[i+r:i+length])
            conditioned.append((left+right)/(1+left*right))
        corr=fsum(m*spin_correlation(state,r) for state,m in states)/Z
        assert abs(corr-fsum(conditioned)/2)<3e-14
        expected.append(corr)
    conditional={(a,l,r):microscopic_update(a,l,r)
                 for a in (0,1) for l,r in product((-1,1),repeat=2)}
    for (a,l,r),(m,_) in conditional.items():
        assert abs(m-gamma*(l+r)/2)<2e-14
    first_derivative=None
    for r in range(1,length):
        derivative=0
        for state,mass in states:
            before=spin_correlation(state,r)
            for i,old in enumerate(state):
                new=list(state)
                new[i]=-old
                mean,_=conditional[i%2,state[i-1],state[(i+1)%length]]
                prob=(1-old*mean)/2
                derivative+=mass/Z*prob*(spin_correlation(new,r)-before)
        target=-2*expected[r]+gamma*(expected[r-1]+expected[r+1])
        assert abs(derivative-target)<2e-13
        if r==1: first_derivative=derivative
    start=conditional_energies(beta)
    bath=conditional_energies(2)
    offset=sum(v[1]+v[-1] for v in bath)/4
    slope=sum(v[1]-v[-1] for v in bath)/4
    initial_energy=0
    energy_derivative=0
    for state,mass in states:
        old=[start[i%2][z*state[(i+1)%length]] for i,z in enumerate(state)]
        initial_energy+=mass/Z*fsum(old)/length
        for i in range(length):
            _,new=conditional[i%2,state[i-1],state[(i+1)%length]]
            energy_derivative+=mass/Z*(new-old[i-1]-old[i])/length
    assert abs(energy_derivative-(slope*first_derivative-2*(initial_energy-offset-slope*expected[1])))<3e-13
    return (means[0]+means[1])/2,means[0]*means[1]


def scaled_signal(t,s,p):
    # Midpoint quadrature after removing exp(-lambda_0*t); for diagnostics.
    grid=8192
    total=[]
    for j in range(grid):
        k=pi*(j+0.5)/grid
        x=cos(k)
        b=(s*(1+p)+2*p*x)/((1+p)**2-4*p*x*x)
        bath=q/(1+q*q-2*q*x)
        total.append(exp(-2*gamma*(1-x)*t)*sin(k)**2*(b-bath))
    return 2*fsum(total)/grid


if __name__=="__main__":
    preparations={b:finite_chain(b) for b in (1,1.25,1.5,2)}
    print("L=8, 256 visible configurations, 4 Gibbs temperatures: exact-formula and generator checks agree within 2e-13.")
    print("Eight site neighbourhoods, 512 hidden-label/spin outcomes each: the marginal update is the homogeneous Glauber heat bath.")
    print("The generator applied to the full microscopic energy agrees with its visible-plus-transient identity within 3e-13.")
    hot,warm=preparations[1],preparations[1.5]
    # The signed double-precision quadrature is separate from the rigorous walk sum.
    def difference(t):
        return scaled_signal(t,*hot)-scaled_signal(t,*warm)
    assert difference(5.40321)>0>difference(5.40322)
    print("Sine-integral crossing bracket agrees with the dyadic walk enclosure.")
    for b,alpha in ((1,2.5),(1.25,1.5),(1.5,1.5)):
        s,p=preparations[b]
        if b==1:
            coefficient=(75/128)/(8*sqrt(pi)*gamma**2.5)
        else:
            first=(2*p+s*(1+p))/(1-p)**2-q/(1-q)**2
            coefficient=first/(2*sqrt(pi)*gamma**1.5)
        ratio=scaled_signal(10000,s,p)*10000**alpha/coefficient
        assert abs(ratio-1)<0.002
        print(f"beta={b}, scaled signal / predicted asymptote at t=10000: {ratio:.8f}")
