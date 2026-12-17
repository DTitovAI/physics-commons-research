"""Exploratory parameter search. Run check.py on the pinned tree for proof."""
import math, numpy as np
from math import sqrt,sin,asin,acos,pi
b=(1+2*sqrt(3))/4;C=b+.5;d=sqrt(.75)
S=lambda q: (np.arcsin(np.sqrt(q))-(1-2*q)*np.sqrt(q*(1-q)))/2
def propose(H,J,V,W):
    # choose parameters using adverse corners 
    r=np.sqrt(1-H**2); R=np.sqrt(1-J**2); a=3*H-4*H**3
    k=(C-V)/b; kap=(C-W)/b
    s=R*d
    q=np.linspace(.00002,.26,600)
    q=np.r_[q,np.geomspace(.00008,.017,90)]
    q.sort()
    G=q*(V+H*(1-q))-r*S(q)
    i=G.argmax()
    t=q.copy()
    t[:i]=np.interp(G[:i],G[i:][::-1],q[i:][::-1])
    # strictly below secant root 
    t=np.maximum(q,t-0.00005)
    x=a*(t*(1-t)-q*(1-q))-W*(t-q)
    y=np.sqrt(1-a*a)*(S(t)-S(q))
    ang=np.arccos(np.clip(-x/np.maximum(y,1e-20),-1,1))
    T0=q*(a*(1-q)-W)
    T=np.minimum(T0+(x*ang+y*np.sin(ang))/math.pi,q*(1-q-W)+ang/math.pi*(t-q)*(1-t-q-W))
    mask=(T0>=T)|(t<=q+.0001)
    t[mask]=q[mask];ang[mask]=0;T[mask]=T0[mask]
    den=k*(1-H)-R*np.sqrt(1-k*k)
    A=.25-S(q)/np.pi
    F=q*(V+H*(1-q))-3*s*S(q)/np.pi-C*(1-R)
    bonus=0*q
    if H>=.25:
        bonus=np.clip(0.96*2*T/den,0,.25)
        bonus[F>0]=0
    margin=F+bonus*(kap-s)
    # actually correlation C wrt s taken at J, monotonic in s as long beta positive 
    w=(W-H*q)*(1-q)
    D=(R*math.pi/2-w/(A+(b-bonus)/3))/(k-s) 
    req=3/(.5+6*H**2/((1-2*H**2)*math.pi))
    close=t*(V+H*(1-t))-r*S(t)-G
    quality=np.minimum.reduce([margin,T, (D-req)/35])
    quality[close< -1e-10]=-5
    m=quality.argmax()
    return quality[m],tuple(int(round(i*10**7))for i in [q[m],t[m],ang[m]/math.pi,bonus[m]])
if __name__=='__main__':
 import json
 from fractions import Fraction as F
 import os
 def build(H,J,V,W,level=0):
    score,val=propose(float(H),float(J),float(V),float(W))
    if score>0.0000002: return list(val)
    if level>22:raise ValueError([float(n) for n in (H,J,V,W)]+[score,val])
    if J-H>2*(W-V): 
       m=(H+J)/2;return [0,build(H,m,V,W,level+1),build(m,J,V,W,level+1)]
    m=(V+W)/2;return [1,build(H,J,V,m,level+1),build(H,J,m,W,level+1)]
 out=[build(p,q,F(533,1000),F(623,1000))for p,q in [(F(1,100),F(1,4)),(F(1,4),F(1,3))]]
 print('leaves',str(out).count('[')//2+1)
 from pathlib import Path
 print('matches supplied subdivision',out==json.loads(Path(__file__).with_name('tree.json').read_text()))
