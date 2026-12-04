"""Construct a nonuniform rectangular mesh for the registered interval checker."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid

TICKS = 1024


def pilot(cutoff):
    # Continuous limit of the first-order enclosure error along each axis.
    rr = np.linspace(0,cutoff,321)
    aa = np.linspace(0,1,81)
    tt = np.linspace(0,1,81)
    r = rr[:,None,None]
    a = aa[None,:,None]
    t = tt[None,None,:]
    c = np.cos(np.pi*a/2)
    dc = (np.pi/2)*np.sin(np.pi*a/2)
    m = (1-t*t)/4
    denr = np.where(r == 0,1,r)
    g = np.where(r == 0,1,-np.expm1(-r)/denr)
    dg = np.where(r == 0,0.5,(1-(1+r)*np.exp(-r))/denr**2)
    u = g+r*c*c*m
    weight = r**3*np.exp(-r)*c**4*m/(u*u+c*c*t*t)**2
    axes = (rr,aa,tt)
    derivatives = (2*u*(dg+c*c*m), (4*u*r*m+2*t*t)*c*dc,
                   2*u*r*c*c*t/2+2*c*c*t)
    densities = []
    for j,derivative in enumerate(derivatives):
        v = weight*derivative
        for k in reversed(range(3)):
            if k != j:
                v = np.trapezoid(v,axes[k],axis=k)
        densities.append(np.sqrt(v))
    return axes,densities


def edges(points,density,count):
    accumulated = cumulative_trapezoid(density,points,initial=0)
    coord = np.interp(np.linspace(0,accumulated[-1],count+1),accumulated,points)
    ticks = np.rint(TICKS*coord).astype(int)
    # Preserve the exact box allocation on the integer mesh.
    ticks[0],ticks[-1] = 0,round(TICKS*points[-1])
    for i in range(1,len(ticks)-1):
        ticks[i] = max(ticks[i],ticks[i-1]+1)
    for i in reversed(range(1,len(ticks)-1)):
        ticks[i] = min(ticks[i],ticks[i+1]-1)
    return list(map(int,ticks))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--cutoff',type=int,default=24)
    parser.add_argument('--counts',nargs=3,type=int,default=(78,40,32))
    args=parser.parse_args()
    assert np.prod(args.counts)<=100000
    axes,densities=pilot(args.cutoff)
    mesh=[edges(p,d,k) for p,d,k in zip(axes,densities,args.counts)]
    obj=dict(zip(('radial_edges','angle_edges','fraction_edges'),mesh))
    obj['frequency_cutoff']=args.cutoff
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(obj,separators=(',',':'))+'\n')
    print('boxes',int(np.prod([len(q)-1 for q in mesh])),
          'pilot constants',[round(float(np.trapezoid(d,p)**2),6) for d,p in zip(densities,axes)])


if __name__=='__main__':
    main()
