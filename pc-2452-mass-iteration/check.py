"""Independent floating-point diagnostics, Python 3 + NumPy. No intervals."""
import numpy as np

if not __debug__:
    raise SystemExit("Assertions required")


def disk(n):
    # D, Fig. 1. Midpoint angular quadrature for the subtracted constant.
    mass, a, Q = .3, .1, 2.
    R = 7*mass/(5*a)
    dr = R/n
    r = dr*(np.arange(n)+.5)
    area = 2*np.pi*r*dr
    angle = (np.arange(2*n)+.5)*np.pi/(4*n)
    const = 4*R*np.mean(np.sqrt(1-(np.outer(r/R,np.sin(angle)))**2),axis=1)*np.pi/2
    # Circular integral by the arithmetic-geometric mean. For the
    # difference Sigma(s)-Sigma(r) the diagonal limit is zero.
    x,y = r[:,None]+r[None,:],np.abs(r[:,None]-r[None,:])
    np.fill_diagonal(y,1.)
    for _ in range(12):
        x,y = (x+y)/2,np.sqrt(x*y)
    K=area[None,:]/x
    np.fill_diagonal(K,0.)
    K+=np.diag(const-K.sum(axis=1))
    answers=[]
    for start in (np.ones(n),np.exp(-10*r)):
        sigma=mass*start/(area@start)
        for step in range(600):
            p=K@sigma
            v=np.sqrt(2*np.maximum(p-a,0))
            t=np.minimum(v,1/(Q*r))
            # Integrate 4(1-Qrt) sqrt(v^2-t^2) from 0 to min(v,1/Qr).
            root=np.sqrt(np.maximum(0,v*v-t*t))
            raw=2*(t*root+v*v*np.arcsin(t/np.maximum(v,1e-100)))
            raw-=4*Q*r*(v**3-root**3)/3
            new=mass*raw/(area@raw)
            err=area@np.abs(new-sigma)
            sigma=new
            if err<2e-12:
                break
        assert err<2e-12 and min(sigma)>=0
        assert np.max(np.diff(sigma))<1e-7 and abs(area@sigma-mass)<1e-12
        answers.append(sigma)
    diff=area@np.abs(answers[0]-answers[1])
    assert diff<1e-8
    print("disk",n,"interpolated edge %.7f, central depth %.7f, two-start L1 %.3g"%
          (np.interp(a,p[::-1],r[::-1]), 2*np.pi*dr*sigma.sum(),diff))


def spherical(n):
    # S and the diagonal lapse block at gamma=lambda=0, n_poly=9/2.
    power=4.5
    r=(np.arange(n)+.5)/n
    volume=4*np.pi*r*r/n
    hi=np.maximum.outer(r,r)
    lo=np.minimum.outer(r,r)
    G=(1/hi-1)*volume[None,:]
    states=[]
    for start in (np.ones(n), r**16):
        rho=start/(volume@start)
        for i in range(1300):
            potential=G@rho
            raw=potential**power
            new=raw/(volume@raw)
            err=volume@np.abs(new-rho)
            rho=new
            if err<1e-12:
                break
        assert err<1e-12
        states.append(rho)
    assert volume@np.abs(states[0]-states[1])<1e-8
    d=power*rho/potential
    # Dirichlet linearization without amplitude projection has top
    # eigenvalue power. Removing the top direction leaves the second.
    f=np.sqrt(d*volume)
    eig=np.linalg.eigvalsh(np.outer(f,f)*(1/hi-1))
    assert abs(eig[-1]-power)<1e-7
    # Check projected derivative independently by direct application.
    radial=G*d[None,:]-np.outer(G@rho,d*volume)
    assert np.linalg.norm(radial@potential,np.inf)<1e-7
    angular=[]
    for j in (1,2):
        mat=np.outer(f,f)*(lo/hi)**j/((2*j+1)*hi)
        angular.append(np.linalg.eigvalsh(mat)[-1])
    print("sphere",n,"radial %.7f, translation %.7f, quadrupole %.7f"%
          (eig[-2],*angular))
    assert eig[-2]<1 and abs(angular[0]-1)<0.01 and angular[1]<1


for size in (160,320,640):
    disk(size)
    spherical(size)
