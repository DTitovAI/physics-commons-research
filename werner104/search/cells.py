"""Moments on cells of the unit sphere. Columns [1,x,y,z,x²-z²,y²-z²,xy,yz,zx].
Polar step pi/n and same azimuthal step. Normalized sphere measure."""
import numpy as np
from functools import lru_cache
@lru_cache(None)
def field(n):
 t=np.arange(n+1,dtype=float)*np.pi/n
 f=np.arange(2*n+1,dtype=float)*np.pi/n
 x=np.cos(t);s=np.sin(t)
 a=[-x,t/2-x*s/2,-x*x/2,-x+x**3/3,s**3/3,-x**3/3]
 b=[f,np.sin(f),-np.cos(f),f/2+np.sin(2*f)/4,f/2-np.sin(2*f)/4,np.sin(f)**2/2]
 def m(i,j):return np.outer(np.diff(a[i]),np.diff(b[j])).ravel()/(4*np.pi)
 p=m(0,0)
 return np.array([p,m(1,1),m(1,2),m(2,0),m(3,3)-m(5,0),m(3,4)-m(5,0),m(3,5),m(4,2),m(4,1)]).T
