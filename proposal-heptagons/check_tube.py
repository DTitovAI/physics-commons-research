"""Recompute local packing bounds from geometry and the sparsely supported edge transfer."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, arb_mat, ctx
import numpy as np

from check_chart_tape import ChartTest, CONTACTS, unit


def dot(x, y):
    return sum((a*b for a, b in zip(x, y)), arb(0))


def infnorm(a):
    return max(sum((abs(a[i,j]).upper() for j in range(a.ncols())), arb(0)).upper()
               for i in range(a.nrows()))


def geometry(test, z):
    points = [(arb(0), arb(0)), (test.distance+z[0], z[1]),
              (test.px+z[3], test.py+z[4])]
    return points, [arb(0), z[2], test.pi7+z[5]]


def harmonics(coeffs):
    """Expand the R/m/S antisymmetrization exactly into T_k(r) sin(7(m a+n b))."""
    out = defaultdict(lambda: arb(0))
    for i, c in enumerate(coeffs):
        if c == 0:
            continue
        k, ij = divmod(i, 25)
        left, right = divmod(ij, 5)
        p, q = (left+1)//2, (right+1)//2
        ls, rs = left in (2, 4), right in (2, 4)
        if ls == rs:
            continue
        inc = [(p,q), (p,-q) if ls else (-p,q)]
        swap = -((-1)**(p+q))
        for a,b in inc:
            for m,n,sign in [(a,b,1), (b,a,swap)]:
                if m<0 or (m==0 and n<0):
                    m,n,sign = -m,-n,-sign
                out[k,m,n] += sign*c
    return [(k,7*m,7*n,c) for (k,m,n),c in out.items() if c != 0]


class Transfer:
    def __init__(self, test, coeffs):
        self.terms = harmonics(coeffs)
        self.xprime = 2/(4-2*test.apothem)
        self.offset = 2*test.apothem+4

    def derivatives(self, r, a, b):
        """Return the three first and six second derivatives in r, a and b."""
        x = (2*r-self.offset)*self.xprime/2
        s = self.xprime
        x2 = x*x
        T = [1, x, 2*x2-1, x*(4*x2-3)]
        dT = [0, s, 4*x*s, (12*x2-3)*s]
        ddT = [0, 0, 4*s*s, 24*x*s*s]
        fr=fa=fb=frr=fra=frb=faa=fab=fbb=arb(0)
        angles = {}
        for k,m,n,c in self.terms:
            if (m,n) not in angles:
                angles[m,n] = (m*a+n*b).sin_cos()
            sin, cos = angles[m,n]
            y,dy,ddy = c*T[k],c*dT[k],c*ddT[k]
            ys,yc,dc = y*sin,y*cos,dy*cos
            fr += dy*sin
            fa += m*yc
            fb += n*yc
            frr += ddy*sin
            fra += m*dc
            frb += n*dc
            faa -= m*m*ys
            fab -= m*n*ys
            fbb -= n*n*ys
        return fr,fa,fb,frr,fra,frb,faa,fab,fbb


def area_derivatives(test, transfer, z, velocity=None):
    """Cartesian gradient and optional straight-line second derivative of adjusted area."""
    points, angles = geometry(test,z)
    (x1,y1),(x2,y2)=points[1:]
    gradient=[y2/2,-x2/2,arb(0),-y1/2,x1/2,arb(0)]
    d2=arb(0)
    if velocity is not None:
        speed=[(arb(0),arb(0),arb(0)), tuple(velocity[:3]),tuple(velocity[3:])]
        d2=velocity[0]*velocity[4]-velocity[1]*velocity[3]
    for i,j in ((0,1),(1,2),(2,0)):
        x,y=[b-a for b,a in zip(points[j],points[i])]
        r2=x*x+y*y
        r=r2.sqrt()
        psi=arb.atan2(y,x)
        fr,fa,fb,frr,fra,frb,faa,fab,fbb=transfer.derivatives(r,angles[i]-psi,angles[j]-psi)
        fx=fr*x/r+(fa+fb)*y/r2
        fy=fr*y/r-(fa+fb)*x/r2
        for idx, sign, angular in ((i,-1,fa),(j,1,fb)):
            if idx:
                k=3*(idx-1)
                gradient[k] += sign*fx
                gradient[k+1] += sign*fy
                gradient[k+2] += angular
        if velocity is not None:
            dx,dy = speed[j][0]-speed[i][0], speed[j][1]-speed[i][1]
            dr=(x*dx+y*dy)/r
            dpsi=(x*dy-y*dx)/r2
            da,db=speed[i][2]-dpsi,speed[j][2]-dpsi
            d2 += (frr*dr*dr+2*fra*dr*da+2*frb*dr*db+faa*da*da+
                   2*fab*da*db+fbb*db*db+fr*r*dpsi*dpsi+2*(fa+fb)*dr*dpsi/r)
    return gradient,d2


def adjusted_transfer(test, release):
    f=release/'runs/f_w030.npy'
    if sha256(f.read_bytes()).hexdigest()!='ced5a7aa9466085f72fb20ffe698897925a71f1d6666e5c24b77d383ff2da1df':
        raise ValueError('Unexpected transfer coefficients')
    co=[arb(float(v)) for v in np.load(f,allow_pickle=False)]
    zero=[arb(0)]*6
    area_grad=area_derivatives(test,Transfer(test,[arb(0)]*100),zero)[0]
    original=dot(area_derivatives(test,Transfer(test,co),zero)[0],test.v)
    basis=[arb(0)]*100
    basis[9]=arb(1)
    single=area_derivatives(test,Transfer(test,basis),zero)[0]
    slope=dot([a-b for a,b in zip(single,area_grad)],test.v)
    mu=-original/slope
    if not arb(-1.1684855e-12)<mu<arb(-1.1684853e-12):
        raise ArithmeticError(f'Inconsistent stationarity correction {mu}')
    co[9]+=mu
    return Transfer(test,co),mu,slope


def contact_bounds(test, z, velocity):
    """Bound unused half-planes and the directional Hessian of each active contact."""
    points, angles=geometry(test,z)
    speed=[(arb(0),arb(0),arb(0)),tuple(velocity[:3]),tuple(velocity[3:])]
    upper=arb(-10)
    curve=[]
    for i,j,m,k in CONTACTS:
        dx,dy=[b-a for b,a in zip(points[j],points[i])]
        vx,vy=unit(angles[j]+2*m*test.pi7)
        for other in range(7):
            nx,ny=unit(angles[i]+(2*other+1)*test.pi7)
            if other!=k:
                upper=max(upper,(nx*(dx+vx)+ny*(dy+vy)-test.apothem).upper())
                continue
            dp,dq=speed[j][0]-speed[i][0],speed[j][1]-speed[i][1]
            ai,aj=speed[i][2],speed[j][2]
            curve.append(-ai*ai*(nx*dx+ny*dy)+2*ai*(-ny*dp+nx*dq)
                         -(aj-ai)*(aj-ai)*(nx*vx+ny*vy))
    return upper,curve


def cell_bounds(test, transfer, z, jac, inverse):
    # DPhi expressed in zeta coordinates. Subtract the center matrix first.
    pert=(arb_mat(test.contacts(z,derivative=True)+[test.v])-jac)*inverse
    q=infnorm(pert)
    dp=pert+arb_mat([[int(i==j) for j in range(6)] for i in range(6)])
    tangent=inverse*dp.solve(arb_mat([[0],[0],[0],[0],[0],[1]]))
    vel=[tangent[i,0] for i in range(6)]
    hp,d2g=contact_bounds(test,z,vel)
    grad,d2b=area_derivatives(test,transfer,z,vel)
    w=dp.transpose().solve(inverse.transpose()*arb_mat([[x] for x in grad]))
    weights=[w[i,0] for i in range(5)]
    return (q, hp, min(x.lower() for x in weights), (d2b-dot(weights,d2g)).lower(),
            max(abs(component).upper() for component in vel))


def verify_chart(test, transfer, chart, max_depth=24):
    _, index, center, jac_list, rho, eta = chart
    jac = arb_mat(jac_list)
    inverse = jac.inv()
    radius = rho*(1+arb(4)/10**10)
    off = max(abs(t).upper() for t in test.contacts(center))
    guard = arb(1)/10**15
    sizes = [sum(float(abs(inverse[i,j]).upper()) for i in range(6)) for j in range(6)]
    # A cell [lo,hi] has exact dyadic endpoints relative to the root radius.
    stack = [([(-1.0,1.0)]*6,0)]
    summary = [arb(0), arb(-10), arb(10), arb(10)]
    max_tangent = arb(0)
    leaves = depth_max = 0
    covered_fraction = Fraction(0)
    while stack:
        box,depth = stack.pop()
        mid = [(lo+hi)/2 for lo,hi in box]
        rad = [(hi-lo)/2 for lo,hi in box]
        z = []
        for i in range(6):
            shift = sum((inverse[i,j]*mid[j] for j in range(6)),arb(0))
            width = sum((abs(inverse[i,j])*rad[j] for j in range(6)),arb(0)).upper()
            z.append(center[i]+radius*(shift+arb(0,width)))
        q, hp, w, b2, tangent = cell_bounds(test, transfer, z, jac, inverse)
        if hp<0 and eta+max(guard,off)<(1-q)*radius and w > arb(17)/1000 and b2 > arb(94)/1000:
            summary[0]=max(summary[0],q)
            summary[1]=max(summary[1],hp)
            summary[2]=min(summary[2],w)
            summary[3]=min(summary[3],b2)
            max_tangent = max(max_tangent, tangent)
            covered_fraction += Fraction(1, 2**depth)
            leaves += 1
            depth_max=max(depth_max,depth)
            continue
        if depth==max_depth:
            raise ArithmeticError(f'Uncovered chart {index}: {box} at {q}, {hp}, {w}, {b2}')
        j = max(range(6),key=lambda k:rad[k]*sizes[k])
        left,right=box.copy(),box.copy()
        left[j]=(box[j][0],mid[j])
        right[j]=(mid[j],box[j][1])
        stack.extend(((right,depth+1),(left,depth+1)))
    if covered_fraction != 1:
        raise ArithmeticError(f"Incomplete six-dimensional cube at chart {index}")
    return (*summary, off, leaves, depth_max, max_tangent)


def central_identities():
    """Compute the five central contacts in Q[u]/(8u^3-4u^2-4u+1)."""
    import sympy as sp
    u=sp.Symbol('u')
    mod=sp.Poly(8*u**3-4*u**2-4*u+1,u,domain=sp.QQ)
    def red(x):
        return sp.rem(sp.Poly(x,u,domain=sp.QQ),mod).as_expr()
    def quotient(a,b):
        return red(a*sp.invert(sp.Poly(b,u,domain=sp.QQ),mod).as_expr())
    def cos(n):
        return red(sp.chebyshevt(abs(n),u))
    def sin_over_s(n):
        return (1 if n>0 else -1)*red(sp.chebyshevu(abs(n)-1,u)) if n else 0
    # The second coordinates are represented after division by sin(pi/7).
    vertex=[(cos(2*j),sin_over_s(2*j)) for j in (1,2,3)]
    (x1,y1),(x2,y2),(x3,y3)=vertex
    a11,a12,a21,a22=y2-y1,y2-y3,x2-x1,x2-x3
    rhs1,rhs2=y2-y1,(1+u)/2-x1+x2
    a=quotient(rhs1*a22-a12*rhs2,a11*a22-a12*a21)
    px,py=red(2*(x1+a*(x2-x1))),red(2*(y1+a*(y2-y1)))
    points=[(0,0),(1+u,0),(px,py)]
    theta=(0,0,1)
    for i,j,m,k in CONTACTS:
        t=theta[i]+2*k+1
        dx,dy=[b-a for b,a in zip(points[j],points[i])]
        g=red(cos(t)*dx+(1-u*u)*sin_over_s(t)*dy+cos(theta[j]+2*m-t)-u)
        if g!=0:
            raise ArithmeticError(f'Central contact polynomial {i,j,m,k}: {g}')
    density=2*(-111+492*u-356*u**2)/97
    if red(7*u-density*(1+u)*py)!=0:
        raise ArithmeticError('Central area ratio')
    return True


def verify_atlas(test, transfer):
    metrics={}
    qmax=arb(0)
    hpmax=arb(-10)
    wmin=arb(10)
    cmin=arb(10)
    cells=depth=0
    gap_lipschitz = tangent_lipschitz = max_eta = arb(0)
    for chart in test.by_index:
        _, idx, center, jac, radius, eta=chart
        q, hp, w, b2, off, n, d, tangent = verify_chart(test, transfer, chart)
        tangent_lipschitz = max(tangent_lipschitz, tangent)
        max_eta = max(max_eta, eta.upper())
        cells+=n
        depth=max(depth,d)
        qmax=max(qmax,q)
        hpmax=max(hpmax,hp)
        wmin=min(wmin,w)
        cmin=min(cmin,b2)
        jac=arb_mat(jac)
        inverse = jac.inv()
        gap_lipschitz = max(gap_lipschitz, (infnorm(inverse)/(1-q)).upper())
        metrics[idx] = (jac, inverse, q, off, center, radius, eta)
    linked=0
    linkratio=arb(0)
    widest=arb(0)
    for sign in (1,-1):
        previous=metrics[0]
        for s,idx,*_ in test.by_index[1:]:
            if sign*s<=0:
                continue
            current=metrics[idx]
            jc,_,_,_,zc,rho,eta=previous
            _,mn,qn,off,zn,_,_=current
            diff=arb_mat([[b-a] for a,b in zip(zc,zn)])
            delta=jc*diff
            ratio=(infnorm(delta)+infnorm(jc*mn)*off/(1-qn))/rho
            parameter=abs(delta[5,0])/eta
            if not (ratio<1 and parameter<1):
                raise ArithmeticError(f'Adjacent exact inverse branches at {idx}')
            linkratio=max(linkratio,ratio.upper())
            widest=max(widest,parameter.upper())
            previous=current
            linked+=1
    if not (qmax < arb(31)/1000 and hpmax < -arb(159)/1000 and
            wmin > arb(17)/1000 and cmin > arb(94)/1000):
        raise ArithmeticError("Uniform constants over the atlas")
    if len(metrics)!=1530 or linked!=1529:
        raise ArithmeticError('Chart atlas count')
    denominator = (gap_lipschitz*gap_lipschitz*max_eta/(arb(17)/1000)
                   + tangent_lipschitz*tangent_lipschitz/(arb(47)/1000))
    # A float only proposes a short rational; the product is checked in balls.
    numerator = int(1000/float(denominator.upper()))
    if numerator <= 0 or not arb(numerator)*denominator < 1000:
        raise ArithmeticError("Unverified squared-displacement coefficient")
    return dict(charts=len(metrics),adjacent_pairs=linked,certified_closed_cells=cells,
                uniform_inverse_norm_upper=str(gap_lipschitz),
                uniform_curve_speed_upper=str(tangent_lipschitz),
                largest_nominal_gap_upper=str(max_eta),
                squared_displacement_lower_coefficient=f"{numerator}/1000",
                independently_proved_stability_coefficients=["17/1000","47/1000"],
                maximum_bisection_depth=depth,maximum_q_upper=str(qmax),
                maximum_other_halfplane_upper=str(hpmax),minimum_contact_gradient_lower=str(wmin),
                minimum_curve_curvature_lower=str(cmin),maximum_gluing_ratio_upper=str(linkratio),
                maximum_center_parameter_ratio_upper=str(widest))


def edge_rigidity(test):
    """Separate the three marked edge lengths and exclude two reflection symmetries."""
    a, x, y = test.distance, test.px, test.py
    diagonal1 = ((x-a)*(x-a)+y*y).sqrt()
    diagonal2 = (x*x+y*y).sqrt()
    if not (0 < x < a and 0 < y and diagonal1 < a < diagonal2):
        raise ArithmeticError("Reference shape or order of the three side lengths")
    # Each sloping edge is incident to a heptagon at orientation zero.
    # Reflection keeps that heptagon fixed only on axes at multiples of pi/7.
    axis_tests = [abs((7*arb.atan2(y,x-a)).sin()), abs((7*arb.atan2(y,x)).sin())]
    if not all(value > arb(1)/10 for value in axis_tests):
        raise ArithmeticError("Possible alternative reflection across a sloping edge")
    return dict(ordered_edge_lengths=[str(diagonal1), str(a), str(diagonal2)],
                sloping_edge_abs_sin_7psi_lower=[str(value.lower()) for value in axis_tests])


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('release',type=Path)
    args=p.parse_args()
    ctx.prec=192
    test=ChartTest(args.release)
    transfer,mu,slope=adjusted_transfer(test,args.release)
    result=dict(precision_bits=ctx.prec,chart_radius_factor="1 + 4/10^10",
                independent_central_polynomial_identities=central_identities(),
                transfer_harmonics=len(transfer.terms),coefficient_9_correction=str(mu),
                coefficient_9_stationarity_slope=str(slope),periodic_equality_geometry=edge_rigidity(test),
                **verify_atlas(test,transfer))
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
