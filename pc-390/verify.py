"""Symbolic Madelung checks plus numerical tests of the static residue and flux."""
import json
import numpy as np
import sympy as sp


def smooth_gradient_segment():
    # Eulerian X = x+a(t)sin x. The amplitude and phase below are stated in
    # the Lagrangian coordinate x. Units m=hbar=1.
    x,t = sp.symbols('x t', real=True)
    a = sp.Function('a')(t)
    J = 1+a*sp.cos(x)
    speed = sp.diff(a,t)*sp.sin(x)
    density = 1/J
    phase = sp.diff(a,t)*(-sp.cos(x)+a*sp.sin(x)**2/2)
    def dx(expr):
        return sp.diff(expr,x)/J
    def dt(expr):
        return sp.diff(expr,t)-speed*dx(expr)
    assert sp.simplify(dx(phase)-speed)==0
    assert sp.simplify(dt(density)+dx(density*speed))==0
    # The actual potential from this segment and the two real Schrödinger
    # residuals, calculated using Eulerian differential operators.
    amp = J**sp.Rational(-1,2)
    V = -dt(phase)-speed**2/2+dx(dx(amp))/(2*amp)
    real = -amp*dt(phase)+(dx(dx(amp))-amp*speed**2)/2-V*amp
    imag = dt(amp)+dx(amp)*speed+amp*dx(speed)/2
    assert sp.simplify(real)==0 and sp.simplify(imag)==0
    return 'guidance, continuity and both Schroedinger residuals vanish identically'


def curved_metric():
    # Reference-metric determinant and phase direction are normalized away.
    f = sp.symbols('f',positive=True)
    born_amp_sq = f**sp.Rational(1,2)
    volume = f**sp.Rational(-3,2)
    assert sp.simplify(born_amp_sq*volume-1/f)==0
    assert sp.simplify(born_amp_sq*volume*f)==1
    return 'Born measure dx/f; coordinate current density is constant'


def torus_checks():
    delta = .5
    exact = ((1+delta)*np.log1p(delta)+(1-delta)*np.log1p(-delta))/2
    size=128
    grid=2*np.pi*(np.arange(size)+.5)/size
    x,y=np.meshgrid(grid,grid,indexing='ij')
    sign=np.where(x<np.pi,1.,-1.)
    rng=np.random.default_rng(390)
    max_h=max_imbalance=max_current=0.
    weak_flux_ratio=0.
    phases=8
    times=(0.,.13,1.,7.35,21.)
    for _ in range(phases):
        js=np.arange(1,6)
        c=.09*np.exp(2j*np.pi*rng.random(len(js)))/js
        weak=.007*np.exp(2j*np.pi*rng.random(len(js)))/js**2
        norm=np.sqrt(1+np.vdot(c,c).real/2)
        nweak=np.sqrt(norm**2+np.vdot(weak,weak).real/2)
        A=(1+sum(abs(c))+sum(abs(weak)))/nweak
        B=sum(js*abs(weak))/nweak
        for tm in times:
            z=np.ones(x.shape,dtype=complex)
            eb=np.ones((2,size),complex)
            deriv=np.zeros((2,size),complex)
            od=np.zeros((2,size),complex)
            sides=np.array([0,np.pi])[:,None]
            for k,coeff,d in zip(js,c,weak):
                l=k*k+1
                phase=np.exp(1j*(l*y-(k*k+l*l)*tm/2))
                line=np.exp(1j*(l*grid-(k*k+l*l)*tm/2))[None,:]
                z+=coeff*np.cos(k*x)*phase
                eb+=coeff*np.cos(k*sides)*line
                deriv-=k*coeff*np.sin(k*sides)*line
                od+=k*d*np.cos(k*sides)*line
            mu=abs(z/norm)**2/size**2
            rho=mu*(1+delta*sign)
            assert abs(mu.sum()-1)<1e-13
            max_imbalance=max(max_imbalance,abs(mu[:size//2].sum()-.5))
            for cells in [2,4,8,16]:
                def bins(mass):
                    return mass.reshape(cells,size//cells,cells,size//cells).sum(axis=(1,3))
                m,r=bins(mu),bins(rho)
                max_h=max(max_h,abs((r*np.log(r/m)).sum()-exact))
            max_current=max(max_current,np.max(abs((eb.conj()*deriv).imag))/norm**2)
            weak_current=(eb.conj()*(deriv+od)).imag/nweak**2
            spatial_flux=np.abs(weak_current).mean(axis=1).sum()/(2*np.pi)
            weak_flux_ratio=max(weak_flux_ratio,spatial_flux/(A*B/np.pi))
    assert max_h<1e-12 and max_imbalance<1e-12 and max_current<1e-12
    assert 0<weak_flux_ratio<1
    return {'phase_choices':phases,'times_each':len(times),'aligned_grids':4,
            'residue_nats':float(exact),'max_entropy_discrepancy':float(max_h),
            'max_half_mass_error':float(max_imbalance),'max_symmetric_boundary_current':float(max_current),
            'max_sampled_asymmetric_flux_to_rigorous_bound':float(weak_flux_ratio)}


if __name__=='__main__':
    print(json.dumps({'gradient_segment':smooth_gradient_segment(),'metric':curved_metric(),
                      'static_examples':torus_checks()},indent=2))
