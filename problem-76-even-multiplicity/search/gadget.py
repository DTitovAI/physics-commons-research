from satmap import *
def rev(x):return int(x[::-1],2)
pairs=[('001000','0011100'),('010111','0100111'),('100111','1000111'),('110111','1100111'),('101110','1001101'),('011101','0110101'),('0000','0000000'),('0011','0000011')]
fix={rev(x)+(64 if len(x)==4 else 0):rev(y) for x,y in pairs}
def edges():
 for x in range(80):
    for i in range(4 if x>=64 else 6):
        if not x>>i&1:yield x,x^(1<<i)
    if x<64 and x%4 in (1,2):yield x,64+(x>>2)
def solve():
 with Solver(name='cadical195') as s:
    for a,v in fix.items():
        for j in range(7):s.add_clause([(7*a+j+1)*(1 if v>>j&1 else -1)])
    for l,(a,b) in enumerate(edges()):
        for j in range(7):
            x=a*7+j+1;y=b*7+j+1
            for h in range(3):
                z=(561+l*3+h)*(1 if j>>h&1 else -1)
                s.add_clause([x,-y,z]);s.add_clause([-x,y,z])
    if not s.solve():print('no');return
    ys=s.get_model()
    f=[sum((ys[i*7+j]>0)<<j for j in range(7)) for i in range(80)]
    assert all((f[x]^f[y]).bit_count()<=1 for x,y in edges())
    print(f)
    return f
if __name__=='__main__':solve()
