"""Thin-layer test of (2), (4) including the moving weight. Floating point."""
import numpy as np
from numpy.polynomial.legendre import leggauss


def layer(n, c, d, factor, nodes, weights, nx):
    h = 1/n
    # y=h*s, sin(kx) completes n cycles over the unit interval.
    bounds = (0., factor, 1.)
    s = np.concatenate([lo+(1+nodes)*(hi-lo)/2
                        for lo,hi in zip(bounds,bounds[1:])])[:,None]
    wt = h*np.concatenate([weights*(hi-lo)/2
                           for lo,hi in zip(bounds,bounds[1:])])[:,None]
    theta = 2*np.pi*np.arange(nx)[None,:]/nx
    co, si = np.cos(theta), np.sin(theta)
    k = 2*np.pi*n
    a = 3.5
    amp = a*np.sqrt(h)
    # Constant above h. Both first derivatives extend continuously.
    f, fp, fpp = s*s*(3-2*s), 6*s*(1-s), 6-12*s
    g, gp, gpp = 16*s*s*(1-s)**2, 32*s*(1-s)*(1-2*s), 32*(1-6*s+6*s*s)
    z = amp*(c*f+d*g*co)
    zx, zy = -amp*k*d*g*si, amp*(c*fp+d*gp*co)/h
    zxx, zyy = -amp*k*k*d*g*co, amp*(c*fpp+d*gpp*co)/h**2
    zxy = -amp*k*d*gp*si/h
    delta = h*factor
    b = a*np.sqrt(h*np.maximum(s,factor))
    bp = np.where(s>factor, a*a/(2*b), 0.)
    q = z/b
    F = np.arctan(q)/b
    Fb = -(np.arctan(q)+q/(1+q*q))/(b*b)
    def avg(field):
        return np.sum(wt*field.mean(axis=1,keepdims=True))
    P = np.sqrt(avg(zxx*zxx+2*zxy*zxy+zyy*zyy))
    lap = zxx+zyy
    I = avg((zx*zx+zy*zy)/(b*b+z*z))
    first = -avg(F*lap)
    second = -avg(Fb*bp*zy)
    L = -np.log(delta)
    assert abs(first) <= np.pi*P*np.sqrt(1+L)/(2*a)
    assert abs(second) <= np.pi*P*np.sqrt(L)/(2*a)
    assert I <= np.pi*P*np.sqrt(1+L)/a
    assert avg((zy/(s*h))**2) <= 4*P**2
    return abs(avg(lap*lap)/P**2-1), abs((first+second)/I-1), second/I, I*h


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    nodes, weights = leggauss(128)
    rows = []
    for c,d in ((1,0),(-1,1.2),(2,.2),(0,1),(.3,2)):
        for factor in (.25,1/128):
            group = np.array([layer(n,c,d,factor,nodes,weights,512)
                              for n in (2,64,4096,1048576)])
            assert np.ptp(group[:,3]) < 1e-9
            rows.extend(group)
    out = np.array(rows)
    assert out[:,0].max()<1e-10 and out[:,1].max()<1e-9
    assert np.max(abs(out[:,2]))>.05
    print('Thin layers', len(out), 'minimum width 2^-20')
    print('Largest relative errors. Laplacian %.2g, primitive %.2g' %
          (out[:,0].max(),out[:,1].max()))
    print('Moving weight term / I ranges from %.6f to %.6f' %
          (out[:,2].min(),out[:,2].max()))
