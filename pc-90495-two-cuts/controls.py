"""Direct rational lower sums for negative controls. No imports from check.py."""
from fractions import Fraction as Q
assert __debug__
def lower(h,U,s,passes,n=160):
    # The left endpoints lower bound each ascending profile.
    # Formula on a complete time bin at j sums the affine integration kernel exactly.
    grid=[s*i/n for i in range(n+1)]
    W=grid
    M=10**9
    for rep in range(passes):
        f=[int(v*M)**2 for v in W]
        g=[int((v+h)*M)**2 for v in W]
        a=3*s*s/(2*n*n*M*M)
        def raw(j,values):
            return sum((2*(j-i)-1)*values[i] for i in range(j))
        y=[U+min(a*raw(j,f),a*raw(j,g)-h) for j in range(n+1)]
        W=[min(u,v) for u,v in zip(y,grid)]
    return y[-1]-s
u=lower(Q('.42'),Q('.75'),Q('.833'),4)
v=lower(Q('.69'),Q('.73'),Q('.75'),1)
print('Full voltage, ordinary clock, four passes: lower excess > 0.02')
assert u>Q('.02')
print('Scaled voltage, ordinary clock, one pass: lower excess > 0.04')
assert v>Q('.04')
print('Both controls fail the desired supersolution test, as expected.')
