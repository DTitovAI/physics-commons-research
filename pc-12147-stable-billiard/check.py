"""Finite diagnostics for the marked specialization, no external packages."""
from fractions import Fraction as Q

def tree(t, ell, depth):
    # Reduce the actual d=3 equation modulo ell, with c_1=1.
    # Only accept completely split trees, including the look-ahead.
    def f(x,y):
        return (x*x*(x-t)+y**3-x*y-t*t*y) % ell
    def regular(x,y):
        return (3*x*x-2*t*x-y) % ell and (3*y*y-x-t*t) % ell
    assert f(0,0)==0 and f(t,0)==0
    if not regular(t,0):
        return False
    level=[(t,0)]
    for step in range(depth):
        nxt=[]
        for x,y in level:
            line=((x,z) if step%2==0 else (z,y) for z in range(ell))
            roots=[a for a in line if f(*a)==0 and a!=(x,y)]
            if len(roots)!=2 or not all(regular(*a) for a in roots):
                return False
            nxt.extend(roots)
        level=nxt
    return len(level)==2**depth

def main():
    checked=0
    for d in range(3,31):
        m=d-1
        for i in range(10):
            r=Q(1,m**i)
            s=r/m
            assert m*m*r>r and 2>r
            for j in range(m):
                assert (m-j)*m*r > (m-j)*s
                for k in range(max(2,j+1),d):
                    assert d-k+(k-j-1)*m*r > (m-j)*s
            assert d*m*s>d*s and 2+m*s>d*s and m*s>s
            checked+=1
    print("valuation checks",checked)
    ell_list=[p for p in range(5,401) if all(p%a for a in range(2,int(p**.5)+1))]
    example=next((p,t) for p in ell_list for t in range(1,p) if tree(t,p,3))
    print("split cubic test (prime, t)",example,"all 8 paths passed")
    # t = -1 gives Fy(-1,0) = 0 even at the first residual point.
    assert all(not tree(p-1,p,0) for p in ell_list)
    print("critical controls rejected",len(ell_list))

if __name__=="__main__":
    main()
