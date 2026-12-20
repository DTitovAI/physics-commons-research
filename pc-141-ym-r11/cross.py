"""Cross-check the scalar proof using a single integer search for the eighth root.
Increase d to the next grid point before solving x^8(1-x^8)>=d."""
def ceiling(p,q):return (p+q-1)//q
scale=2**100
V=scale**8
A=ceiling(61*scale,2000)
caps=[30073,29051,26706,21818,13603,4727,500,5]
for j,cap in enumerate(caps,1):
    h=0
    for k in range(16,32):
        for i in range(4):
            v=(k+1)**i*k**(3-i)
            D=ceiling(v*(A+h),8192)
            assert D*7<scale
            def valid(x):
                y=x**8
                return y*(V-y)*scale>=D*V*V
            left,right=0,4*scale//5
            assert valid(right) and 5*right**8<V
            while left+1<right:
                m=(left+right)//2
                if valid(m):right=m
                else:left=m
            assert valid(right) and not valid(left)
            h+=ceiling(((k+1)*scale-k*right)*right**k*65536,v*k*(k+1)*scale**k)
    A=16*h
    assert 10**6*A<=cap*scale
    print('step',j,'cap in millionths',cap,'holds')

