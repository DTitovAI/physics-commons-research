"""Checks on the public drawing, not original detector data.
Use the HUSCAP PDF specified in sources.md. No network requests.
"""
from pathlib import Path
from hashlib import sha256
from math import sqrt
import sys
import numpy as np
import pdfplumber

if not __debug__:
    raise SystemExit("Run without -O")
article = Path(sys.argv[1])
assert sha256(article.read_bytes()).hexdigest() == (
    "e01839c3b7fa5a54885559a22ba744968767c0b6ce5a6b4d4d39f8c32d7d4720")
print("pdfplumber", pdfplumber.__version__, "numpy", np.__version__)

def mid(o, a='x0', b='x1'):
    return (o[a]+o[b])/2

with pdfplumber.open(article) as pdf:
    p, page = pdf.pages[5:7]
    ticks = [mid(p.curves[i]) for i in (429,433,437,441)]
    def energy(x):
        return 3360+60*(x-ticks[0])/(ticks[-1]-ticks[0])
    assert max(abs(energy(t)-e) for t,e in zip(ticks,range(3360,3421,20))) < .04
    verticals = [o for o in p.rects if 431<o['x0']<471 and
                 172<o['top']<191 and o['height']>3 and o['width']<1]
    brackets = sorted(energy(mid(o)) for o in verticals)
    assert len(brackets)==4
    zero = mid(p.curves[69],'top','bottom')
    dots = [o for o in p.curves if 378<o['x0']<520 and 150<o['top']<250
            and isinstance(o['non_stroking_color'],tuple)
            and o['non_stroking_color'][1]>.99]
    assert len(dots)==134
    e,h = np.array(sorted((energy(mid(o)),zero-mid(o,'top','bottom'))
                          for o in dots)).T
    print("3b ticks, zero (pt)",ticks,round(zero,4))
    print("3b brackets (meV)",np.round(brackets,4))
    mask = e[h>h.max()/2]
    print("3b red peak meV, height pt (x200), outer dot centres above half height",
          np.round([e[h.argmax()],h.max(),mask.min(),mask.max()],4))
    for j in (0,2):
        a,b = brackets[j:j+2]
        win = (e>=a)&(e<=b)
        print("dots in bracket",win.sum(),"height range (pt)",
              np.round([h[win].min(),h[win].max()],4))
    # A check on taking the midpoint of every outline rather than its extrema.
    polygons = [page.curves[i]['pts'] for i in range(31,24,-1)]
    baseline = page.curves[2]
    x0,x1 = baseline['x0'],baseline['x1']
    assert abs(x0-105.89)<.01 and abs(x1-242.4)<.01
    assert [len(o) for o in polygons]==[419,407,392,405,405,344,267]

def from_time(t):
    return x0+(x1-x0)*(4+t)/8

def cut(poly,a,b,n):
    # Every vertical line is intersected with the entire closed stroke.
    # Return an outer envelope and its middle, in PDF points.
    xx = from_time(a+(b-a)*(np.arange(n)+.5)/n)
    ends = np.array(poly+[poly[0]])
    left,right = ends[:-1],ends[1:]
    keep = left[:,0]!=right[:,0]
    left,right = left[keep],right[keep]
    s = (xx[:,None]-left[:,0])/(right[:,0]-left[:,0])
    y = np.where((s>=0)&(s<=1),left[:,1]+s*(right[:,1]-left[:,1]),np.nan)
    low,high = np.nanmin(y,axis=1),np.nanmax(y,axis=1)
    assert np.isfinite(low+high).all()
    return np.array([low.mean(),high.mean()])

def window(a,b,n):
    return np.array([cut(o,a,b,n) for o in polygons])

c=1+sqrt(3)
w=np.array([1,-c,c,0,-c,c,-1])
w=w/sum(abs(w))
theta=np.arange(7)*np.pi/12
assert all(abs(w@np.exp(1j*m*theta)) < 1.e-13 for m in (0,2,4))
for n in (256,1024):
    ref=window(-3.92,-3.30,n)
    signal=window(-.12,.12,n)
    u=(ref-signal).mean(1)
    print("4a points per window",n,"midline contrasts (pt)",np.round(u,5))
    print("quartic residual pt, fractional rescaling floor",
          np.round([w@u,abs(w@u)/(abs(w)@abs(u))],6))
    if n==1024:
        neg=window(-.90,-.52,n)
        print("negative delay contrasts (pt)", np.round((ref-neg).mean(1),5))
        print("negative delay residual (pt)",round(w@(ref-neg).mean(1),6))
        # Bound if each chosen centre lies anywhere in its vertical cross-section.
        half=(ref[:,1]-ref[:,0]+signal[:,1]-signal[:,0])/2
        print("central ambiguity allowance, excess (pt)",
              np.round([abs(w)@half,abs(w@u)-abs(w)@half],6))
        half2=(ref[:,1]-ref[:,0]+neg[:,1]-neg[:,0])/2
        print("negative ambiguity allowance, excess (pt)",
              np.round([abs(w)@half2,abs(w@(ref-neg).mean(1))-abs(w)@half2],6))
        for v in (signal,neg):
            z=ref.mean(1)-v.mean(1)
            print("90/0 contrast ratio",round(z[-1]/z[0],6))
