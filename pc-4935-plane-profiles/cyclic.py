"""Check the local carry and plaquette rules of the cyclic-layer construction."""
from itertools import product
for n,m in [(4,2),(6,2),(6,3),(8,4),(12,3),(12,6),(3,3)]:
    s=n//m
    count=0
    for t,u,v in product(range(s),repeat=3):
        for w,w2 in product(range(m),repeat=2):
            a=(u-t+s*w)%n
            b=(v-u+s*w2)%n
            assert (m*a-m*u+m*t)%n==0
            assert (m*b-m*v+m*u)%n==0
            un=(u+1)%s
            carry=(u+1)//s
            assert (a+1-(un-t+s*(w+carry)))%n==0
            assert (b-1-(v-un+s*(w2-carry)))%n==0
            assert ((a+s-(u-t))%n)//s==(w+1)%m
            closing=(t-v)%n
            assert (a+b+closing)%n==s*((w+w2)%m)
            count+=1
    print(n,m,count,"local checks passed")
