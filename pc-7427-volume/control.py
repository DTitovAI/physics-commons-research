"""Sensitivity diagnostic only. Does the same enclosure pass without the F5 savings?"""
import certify as c
from math import log2
from fractions import Fraction
if not __debug__:
    raise RuntimeError("Use Python without -O")
original=c.dual
def no_savings(vv,orth,dec,w):
    return original(vv,orth,Fraction(0),w)
c.dual=no_savings
for i in (0,1):
    p0,v,loss,goal=c.CASES[i]
    c.CASES[i]=(p0,v,loss,0)
    ratio=c.enclose(i,1024,False)[3]
    assert ratio**100<2**goal
    print('unused savings, diagnostic only, rate argument as bits',format(log2(ratio),'.6f'))
