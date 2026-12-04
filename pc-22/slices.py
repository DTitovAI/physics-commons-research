"""Calculate the optimum parallel-plane sweepout for the cubic support family.

The returned floating point values only select trial levels and multipliers.
The independent ball-arithmetic enclosure is in certify_slices.py.
"""
import numpy as np
from scipy.optimize import minimize_scalar


def optimal_multipliers(a, theta, directions, weights):
    c,s = np.cos(theta),np.sin(theta)
    y = s*directions
    t = 1.5*a*c*s*s
    lam = t - 3*a*c*y*y
    for _ in range(7):
        u = 1+lam*lam
        z = y+c*lam
        first = lam/np.sqrt(u)+a*(3*c*z*z/u-2*lam*z**3/u**2)
        second = u**(-1.5)+a*(6*c*c*z/u-12*c*lam*z*z/u**2
                               -2*z**3/u**2+8*lam*lam*z**3/u**3)
        residual = first-t
        dt = (np.dot(weights,residual/second)-np.dot(weights,lam))/np.dot(weights,1/second)
        lam += (dt-residual)/second
        t += dt
    h = np.sqrt(1+lam*lam)+a*(y+c*lam)**3/(1+lam*lam)
    return t,lam,float(np.dot(weights,h-t*lam))


def directions(n):
    ang = 2*np.pi*np.arange(n//2+1)/n
    weights = np.full(n//2+1,2/n)
    weights[[0,-1]] = 1/n
    return np.cos(ang),weights


def best(a,n=256):
    x,w = directions(n)
    def fun(theta):
        return optimal_multipliers(a,theta,x,w)[2]
    result=minimize_scalar(fun,bounds=(0,np.pi/2),method='bounded',options={'xatol':1e-12})
    return result.x,result.fun


if __name__=='__main__':
    for a in (.25,.125,.065,.04,.025):
        theta,ratio=best(a)
        print(f'a={a:.6f}  theta={theta:.10f}  plane width={ratio:.15f}  '
              f'quartic ratio={(ratio-1+a*a/12)/a**4:.10f}')
