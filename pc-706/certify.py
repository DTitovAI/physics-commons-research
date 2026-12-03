"""Validated Fourier continuation for a finite interval of the Wright cycle.

Run with python-flint, NumPy and SciPy. Arb performs every acceptance comparison.
NumPy/SciPy supply only the proposed finite Fourier centres.
"""
import argparse
import json
import math
from functools import lru_cache
from flint import arb, acb, arb_mat, ctx
from fourier import center


I=acb(0,1)
S=arb(3)/2  # upper bound for |exp(ix)| in the real/imaginary l1 norm


def one(z):
    return abs(z.real)+abs(z.imag)


def vector_norm(values, weights):
    return sum(w*abs(x) for w,x in zip(weights,values))


def real_vector(modes):
    return [v for z in modes for v in (z.real,z.imag)]


def weighted_norm_columns(matrix, weights):
    return max((sum(weights[i]*abs(matrix[i,j]) for i in range(len(weights)))/weights[j]).upper()
               for j in range(len(weights)))


def jacobian_change(U0,U1,U2,dtau,domega,v0,v1,dr,p):
    """Bounds on the three input blocks, in the weighted operator norm."""
    freq=S*(domega*U2+v1)*(1+p*(U0+v0))+p*S*U1*v0+dr*S*U1*U0
    modes=dtau+S*domega+p*S*(domega*(U0+v0)+2*v0+domega*U1)+2*dr*S*U0
    return max(y.upper() for y in [v1,freq,modes])


@lru_cache(None)
def sample_phases(n,grid):
    return [[(I*k*(2*j+1)*arb.pi()/grid).exp() for k in range(1,n+1)] for j in range(grid)]


def certify_two_phases(a,shift,omega_upper):
    if a.harmonics[0]+shift<1 and a.harmonics[1]+shift<arb(3).sqrt() and omega_upper<2*arb.pi()/3:
        return
    grid=64
    values=[]
    derivs=[]
    for phases in sample_phases(a.n,grid):
        terms=[a.c[k]*phases[k-1] for k in range(1,a.n+1)]
        midpoint=2*sum(z.real for z in terms)
        derivative=-2*sum(k*z.imag for k,z in enumerate(terms,1))
        v=midpoint+arb(0,shift+a.u[1]*arb.pi()/grid)
        dv=derivative+arb(0,shift+a.u[2]*arb.pi()/grid)
        values.append(1 if v>0 else -1 if v<0 else 0)
        derivs.append(1 if dv>0 else -1 if dv<0 else 0)
    starts=[j for j,v in enumerate(values) if v==0 and values[(j-1)%grid]!=0]
    assert len(starts)==2
    ends=[]
    for start in starts:
        j=start
        direction=-values[(j-1)%grid]
        while values[j%grid]==0:
            assert derivs[j%grid]==direction
            j+=1
        assert values[j%grid]==direction
        ends.append(j)
    for k in [0,1]:
        separation=(starts[1-k]-ends[k])%grid
        assert 2*arb.pi()*separation/grid>omega_upper


class Centre:
    def __init__(self,x,r):
        self.n=n=len(x)//2
        self.r=r
        # An IEEE-754 float supplied by the heuristic is a specific real dyadic number.
        self.x=[arb(float(v)) for v in x]
        self.tau,self.w=self.x[:2]
        self.weights=[1,1]+[2*k for k in range(2,n+1) for _ in range(2)]
        self.c={1:acb(1)}
        for k in range(2,n+1):
            self.c[k]=acb(self.x[2*k-2],self.x[2*k-1])
        self.c.update({-k:z.conjugate() for k,z in list(self.c.items())})
        self.phase={k:(-I*k*self.w).exp() for k in range(-3*n,3*n+1)}
        self.u=[sum(abs(k)**j*one(z) for k,z in self.c.items()) for j in range(3)]
        self.harmonics=[sum(abs(k)**j*abs(z) for k,z in self.c.items() if abs(k)>1) for j in [0,1]]
        self.bb={}
        self.bw={}
        for k in range(1,2*n+1):
            pairs=[(ell,self.phase[ell]*z*self.c[k-ell]) for ell,z in self.c.items() if k-ell in self.c]
            self.bb[k]=sum((a for _,a in pairs),acb(0))
            self.bw[k]=sum((-I*ell*a for ell,a in pairs),acb(0))

    def residual(self,k):
        c=self.c.get(k,acb(0))
        return self.tau*c+(self.phase[k]*c+self.r*self.bb[k])/(I*k)

    def derivative(self,k,j):
        if j==0:
            return self.c.get(k,acb(0))
        if j==1:
            return -self.phase[k]*self.c.get(k,acb(0))+self.r*self.bw.get(k,acb(0))/(I*k)
        ell=j//2+1
        direction=I if j%2 else acb(1)
        z=acb(0)
        for signed,h in [(ell,direction),(-ell,direction.conjugate())]:
            ci=self.c.get(k-signed)
            if ci is not None:
                z+=(self.phase[signed]+self.phase[k-signed])*h*ci
        diagonal=direction if k==ell else acb(0)
        return self.tau*diagonal+(self.phase[k]*diagonal+self.r*z)/(I*k)


def slab(x,r,d):
    a=Centre(x,r)
    n=a.n
    # Finite real Jacobian and all possible nonzero tail rows for its input columns.
    columns=[[a.derivative(k,j) for k in range(1,2*n+1)] for j in range(2*n)]
    J=arb_mat([real_vector(col[:n]) for col in columns]).transpose()
    A=J.inv()
    invtau=1/a.tau
    M=max(weighted_norm_columns(A,a.weights),invtau.upper())

    def tailnorm(entries):
        return sum(2*k*one(v) for k,v in enumerate(entries,n+1))

    def lowA(entries):
        return (A*arb_mat([[v] for v in real_vector(entries[:n])])).entries()

    def normA(entries):
        return vector_norm(lowA(entries),a.weights)+invtau*tailnorm(entries[n:])

    # Finite input columns have exactly zero low defect. Tail columns with j>2N
    # cannot couple into the low block at this finite centre.
    U0,U1,U2=a.u
    Z=max((invtau*tailnorm(col[n:])/a.weights[j]).upper() for j,col in enumerate(columns))
    for ell in range(n+1,2*n+1):
        for coordinate in range(2):
            j=2*ell-2+coordinate
            col=[a.derivative(k,j) for k in range(1,ell+n+1)]
            col[ell-1]-=a.tau*(I if coordinate else 1)
            Z=max(Z,(normA(col)/(2*ell)).upper())
    Z=max(Z,(invtau*S*(1+2*r*U0)/(2*n+1)).upper())
    assert Z<1
    Y0=normA([a.residual(k) for k in range(1,2*n+1)])
    fr=[a.bb[k]/(I*k) for k in range(1,2*n+1)]
    tangent=[-v for v in lowA(fr)]
    length=vector_norm(tangent,a.weights)
    v={k:acb(tangent[2*k-2],tangent[2*k-1]) for k in range(2,n+1)}
    v.update({-k:z.conjugate() for k,z in list(v.items())})
    v[1]=v[-1]=acb(0)
    V=[sum(abs(k)**j*one(z) for k,z in v.items()) for j in range(3)]
    interval=arb(0,d)
    cp={k:z+interval*v[k] for k,z in a.c.items()}
    tp=a.tau+interval*tangent[0]
    wp=a.w+interval*tangent[1]
    rp=r+interval
    ep={k:(-I*k*wp).exp() for k in cp}
    g={k:ep[k]*z for k,z in cp.items()}
    dg={k:ep[k]*(v[k]-I*k*tangent[1]*z) for k,z in cp.items()}
    pred_tangent=[]
    for k in range(1,2*n+1):
        indices=[l for l in cp if k-l in cp]
        b=sum((g[l]*cp[k-l] for l in indices),acb(0))
        db=sum((dg[l]*cp[k-l]+g[l]*v[k-l] for l in indices),acb(0))
        pred_tangent.append(tangent[0]*cp.get(k,acb(0))+tp*v.get(k,acb(0))
                            +(dg.get(k,acb(0))+b+rp*db)/(I*k))
    Yt=normA(pred_tangent).upper()
    # Balls are centered on the affine predictor, not on a fixed vector for a whole cell.
    Y=Y0+d*Yt
    E=(arb(2)*Y/(1-Z)).upper()
    p=r+d
    variation=jacobian_change(U0,U1,U2,d*abs(tangent[0])+E,d*abs(tangent[1])+E,
                              d*V[0]+E,d*V[1]+E,d,p)
    contraction=(Z+M*variation).upper()
    assert contraction<1 and Y+contraction*E<E, ("contraction",float(r),float(contraction))
    up=[u+d*vj for u,vj in zip(a.u,V)]
    predictor_change=jacobian_change(*up,E,E,E,E,0,p)
    fr_variation=S*E*((1+up[1])*(up[0]+E)+up[0])
    tangent_error=((Yt+M*(predictor_change*length+fr_variation))/(1-contraction)).upper()
    tau,omega=a.tau,a.w
    region=arb(0,E)
    terror=arb(0,tangent_error)
    alpha_prime=((tangent[1]+terror)*(tp+region)-(wp+region)*(tangent[0]+terror))/(tp+region)**2
    omega_prime=tangent[1]+terror
    assert tp+region>0 and wp+region>0
    certify_two_phases(a,d*V[1]+E,wp.upper()+E)
    assert alpha_prime>0 and omega_prime<0, ("derivative",float(r),float(alpha_prime.lower()),
                                               float(omega_prime.upper()),float(tangent_error))
    center_error=(Y0/(1-contraction)).upper()
    cbox=arb(0,center_error)
    center_alpha=(omega+cbox)/(tau+cbox)
    return a.x,a.weights,E,center_error,center_alpha,alpha_prime,omega_prime,contraction,tangent


BLOCKS = (
    (90, 355, 1000, 10, 1577, 1674),
    (700, 910, 2000, 12, 1673, 1752),
    (2250, 2725, 5000, 15, 1751, 1852),
    (5400, 5950, 10000, 18, 1851, 1924),
    (11800, 12820, 20000, 20, 1923, 2002),
)


def run(first,last,den,n,coverage=None):
    previous=None
    guess=None
    bounds=[]
    for i in range(first,last+1):
        r=arb(i)/den; step=arb(1)/den
        guess=center(n,float(r),guess)
        x,weights,R,Rc,alpha,ap,wp,Z,tangent=slab(guess,r,step)
        if previous:
            old,oldR,slope=previous
            displacement=vector_norm([aa+step*c-bb for aa,bb,c in zip(old,x,slope)],weights)
            assert displacement+Rc<oldR, ("gluing",i,float(displacement+Rc),float(oldR))
        previous=x,R,tangent
        if i==first: left=alpha
        bounds.append((math.nextafter(float(ap.lower()),-math.inf),
                       math.nextafter(float(wp.upper()),math.inf),
                       math.nextafter(float(Z.upper()),math.inf)))
    if coverage is not None:
        assert left.upper() < arb(coverage[0])/1000
        assert alpha.lower() > arb(coverage[1])/1000
    return {"amplitude_centers":[first,last],"denominator":den,"modes":n,"cells":len(bounds),
            "first_alpha_midpoint":float(left.mid()),"last_alpha_midpoint":float(alpha.mid()),
            "alpha_interval_in_millesimals":coverage,
            "first_alpha_upper":math.nextafter(float(left.upper()),math.inf),
            "last_alpha_lower":math.nextafter(float(alpha.lower()),-math.inf),
            "minimum_alpha_derivative_lower":min(x[0] for x in bounds),
            "maximum_frequency_derivative_upper":max(x[1] for x in bounds),
            "maximum_contraction_bound":max(x[2] for x in bounds)}


def check_block(block):
    ctx.prec = 100
    first, last, den, modes, lower, upper = block
    return run(first, last, den, modes, [lower, upper])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--block", type=int, choices=range(1, len(BLOCKS)+1))
    parser.add_argument("--jobs", type=int, default=1, help="parallel blocks (default 1)")
    args = parser.parse_args()
    ctx.prec = 100
    if args.block:
        results = check_block(BLOCKS[args.block-1])
    else:
        assert arb(BLOCKS[0][4])/1000 < arb.pi()/2 + arb(683)/100000
        assert all(a[5] >= b[4] for a,b in zip(BLOCKS, BLOCKS[1:]))
        assert BLOCKS[-1][5] >= 2000
        if args.jobs == 1:
            results = [check_block(b) for b in BLOCKS]
        else:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(max_workers=args.jobs) as pool:
                results = list(pool.map(check_block, BLOCKS))
    print(json.dumps(results, indent=2))
