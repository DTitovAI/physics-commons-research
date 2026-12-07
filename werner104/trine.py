"""Exact yes/no test *inside the response class of Section 5* at the target.
Any nondegenerate rank-one three-outcome qubit POVM is determined up to O(3)
by its three trace weights (half traces). No floating point is used.
Pass three rational arguments, e.g. python3 -I trine.py 27/77 25/77 25/77
"""
from fractions import Fraction as F
from itertools import permutations
import sys
K=F(13749,9800)
def classify(weights):
    w=tuple(map(F,weights))
    if len(w)!=3 or sum(w)!=1 or min(w)<=0 or max(w)>F(1,2):
        raise ValueError('three positive weights of sum 1, each at most 1/2, required')
    if 2*max(w)*K>1:return False,None
    x=sum(a*a for a in w)/2
    t=[x-a*a for a in w]
    if min(t)<=0:raise ArithmeticError('angle check')
    p=t[0]*t[1]*t[2]
    z=sum(p/u for u in t)
    # K_opt^2 = p / z^2. beta_i = (p / t_i) / z.
    beta=[(p/u)/z for u in t]
    k2=p/z**2
    if not (sum(beta)==1 and max(beta)<F(1,2) and all(a*a*k2==b*(1-b) for a,b in zip(w,beta))):
        raise ArithmeticError('Gram factorization')
    if k2<K*K:return False,None
    delta=tuple(b/a for b,a in zip(beta,w))
    if not (sum(a*b for a,b in zip(w,delta))==1 and all(3*u+k2/u<=6 for u in delta)):
        raise ArithmeticError('trace budget')
    return True,delta
def test():
    hits=0;total=0
    # The section on asymmetric trines gives an independent closed form.
    for i in range(4000,5501):
        c=F(i,10000)
        w=[c/(1+c),1/(2*(1+c)),1/(2*(1+c))]
        ok,d=classify(w)
        if ok!=((1-2*c*c)>=K*K*(1-c)**2):raise ArithmeticError('tilted mismatch')
        if ok and (d[0]!=c/(1-c) or d[1]!=(1-2*c*c)/(1-c)):raise ArithmeticError('delta mismatch')
    for i in range(1,101):
        for j in range(i,151):
            l=300-i-j
            if l>150 or l<j:continue
            w=[F(x,300) for x in (i,j,l)]
            ok,d=classify(w)
            if not all(classify(u)[0]==ok for u in set(permutations(w))):raise ArithmeticError('permutation')
            hits+=int(ok);total+=1
    print('PASS 1501 tilted trines and all permutations of',total,'unordered triples (denominator 300)')
    print(hits,'triples covered at k =',K,'by this criterion')
    print('Unequal weights 32/100, 33/100, 35/100:',classify(('32/100','33/100','35/100')))
if __name__=='__main__':
    if len(sys.argv)>1:
        ans,ds=classify(sys.argv[1:])
        print('Covered, delta = '+', '.join(map(str,ds)) if ans else 'Outside this quadratic class. No inference of a Bell violation.')
    else:test()
