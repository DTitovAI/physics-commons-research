"""Check both oblique periods at all 128 circumferences using binary linear maps."""
import json
from math import gcd, lcm
from pathlib import Path

from sympy import factorint


def divmod2(a, b):
    q = 0
    while a.bit_length() >= b.bit_length():
        shift = a.bit_length()-b.bit_length()
        q |= 1 << shift
        a ^= b << shift
    return q, a


def apply(columns, vector):
    value = 0
    while vector:
        bit = vector & -vector
        value ^= columns[bit.bit_length()-1]
        vector ^= bit
    return value


def power_tables(radius, max_exponent):
    h = (1 << radius) + 1
    while True:
        q, r = divmod2(h,7)
        if r:
            break
        h = q
    n = h.bit_length()-1
    mask = (1<<n)-1
    xcols, ycols = [], []
    for i in range(2*n):
        v = 1 << i
        a, b = v & mask, v >> n
        const = divmod2(b ^ (b<<1) ^ (b<<2),h)[1]
        linear = a ^ divmod2(b ^ (b<<1),h)[1]
        xcols.append(const | (linear << n))
        ycols.append((const ^ divmod2(a ^ (a<<1),h)[1]) | (a << n))
    xt, yt = [xcols], [ycols]
    for _ in range(1,max_exponent.bit_length()):
        for table in (xt,yt):
            prev = table[-1]
            table.append([apply(prev,col) for col in prev])
    return xt, yt


def act(table, exponent, v=1):
    i = 0
    while exponent:
        if exponent & 1:
            v = apply(table[i],v)
        exponent >>= 1
        i += 1
    return v


def certify(d, returns):
    assert returns(d)
    for p in factorint(d):
        assert not returns(d//int(p))


def main():
    rows = json.loads(Path(__file__).with_name('mixed_orders.json').read_text())
    for radius,s,d,e,axis in rows:
        xt,yt = power_tables(radius,axis)
        certify(axis, lambda k: act(xt,k)==1)
        certify(s*d, lambda k: act(xt,k,act(yt,k))==1)
        certify(s*e, lambda k: act(xt,k)==act(yt,k))
        assert axis==2*s*lcm(d,e) and gcd(d*e,s)==1
        # A basis of the full predicted lattice: map a=sA, b=sB, with
        # A+B=2d j and A-B=2e k. Coprimality with s and parity justify this.
        for a,b in ((s*d,s*d),(s*e,-s*e)):
            assert act(xt,a%axis,act(yt,b%axis))==1
    print(f'{len(rows)} binary-matrix checks of axial and both oblique exact orders passed')


if __name__ == '__main__':
    main()
