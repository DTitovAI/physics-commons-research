"""Carry the new gain through the original continuum estimates."""
from radial import F
from bounds import Bcurve, lattice, weights, shells
from angles import basic

def check():
    basic()
    w, layers=weights(),shells()
    pad=F(7152,10**8)
    table=[]
    for j in range(61):
        t=F(j,80)
        low,up=Bcurve(t,w)
        table.append((low,up,lattice(t,layers)))
    abs_upper=rel_upper=F(0)
    for j in range(60):
        left,_,cr=table[j]
        right=left if j==0 else 2*left-table[j-1][1]
        cn=table[j+1][2]
        num=max(cr-left,cn-right)-pad
        den=3/(F(9,4)-4*F(j,80)**2)-max(cr,cn)
        assert den>0 and num>=0
        abs_upper=max(abs_upper,num)
        rel_upper=max(rel_upper,num/den)
    print('uniform absolute upper',abs_upper)
    print('uniform relative upper',rel_upper)
    assert abs_upper<F('.003845') and rel_upper<F('.0029995')
    for j in (0,20):
        low,_,cr=table[j]
        h=3/(F(9,4)-4*F(j,80)**2)
        print('delta',F(j,80),'relative upper',(cr-low-pad)/(h-cr))
    coulomb=table[20][0]+pad-F(3,2)
    print('Coulomb lower',coulomb)
    assert coulomb>F('-1.448035')
    print('PASS continuum')
if __name__=='__main__':
    assert __debug__
    check()
