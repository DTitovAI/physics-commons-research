"""Exact arithmetic support for the entropy basis, with the masks of coordinates.md."""
from fractions import Fraction as F
from itertools import combinations,product
A,B,C,D=1,2,4,8
def dots(h):
 def e(S):return h[S-1] if S else 0
 def i(a,b,c=0):return e(a+c)+e(b+c)-e(c)-e(a+b+c)
 x=i(A,B)-i(A,B,C)-i(A,B,D)-i(C,D)
 return [x,i(A,B,C),i(A,C,B),i(B,C,A),i(A,B,D),i(A,D,B),i(B,D,A),
         i(C,D),i(C,D,A),i(C,D,B),i(A,B,C+D)]+[e(15)-e(15-j) for j in (A,B,C,D)]
def unit(k):return [int(i==k) for i in range(15)]

M=list(zip(*(dots(unit(i)) for i in range(15))))
v=[2 if m.bit_count()==1 else 3 if m.bit_count()==2 and m!=12 else 4 for m in range(1,16)]
r=[[min((m&s).bit_count(),q) for m in range(1,16)] for s,q in zip(
    [11,5,6,7,9,10,15,13,14,15,1,2,4,8],[1]*7+[2,2,3]+[1]*4)]
def check_basis():
 if not __debug__:raise RuntimeError("enable assertions")
 for j,h in enumerate([v]+r):
  assert dots(h)==unit(j)
  t=[0]+h
  for i in (1,2,4,8):
   for s in range(16):
    if s&i:continue
    assert t[s|i]>=t[s]
    for b in (1,2,4,8):
     if b!=i and not s&b:assert t[s|i]+t[s|b]>=t[s]+t[s|i|b]
 print("15 basis pairings and Shannon checks passed")
