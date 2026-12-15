"""Uniform contraction for the even family. The short table is the only constant."""
from stars import check_map

BOX = (
    24,16,16,17,28,24,20,16,88,80,80,81,92,88,84,80,
    88,80,80,81,92,88,84,80,80,81,82,83,88,89,80,81,
    16,80,80,81,20,16,84,80,80,81,82,83,84,80,86,82,
    80,112,112,113,84,80,80,81,112,113,114,115,80,81,82,83,
    0,16,16,80,64,80,80,88,64,80,80,84,96,112,112,80
)


def reverse(s):
    return int(s[::-1], 2)


def check_box():
    assert len(BOX) == 80 and all(0 <= z < 128 for z in BOX)
    edges = 0
    for j in range(80):
        for b in range(6 if j < 64 else 4):
            if not (j >> b & 1):
                assert (BOX[j] ^ BOX[j ^ (1 << b)]).bit_count() <= 1
                edges += 1
        if j < 64 and j % 4 in (1,2):
            assert (BOX[j] ^ BOX[64 + j//4]).bit_count() <= 1
            edges += 1
    assert edges == 256
    prescribed = [('001000','0011100'),('010111','0100111'),
                  ('100111','1000111'),('110111','1100111'),
                  ('101110','1001101'),('011101','0110101'),
                  ('0000','0000000'),('0011','0000011')]
    for a, b in prescribed:
        assert BOX[reverse(a) + (64 if len(a) == 4 else 0)] == reverse(b)


def sides(n):
    assert n >= 6 and n % 2 == 0
    k = n//2-1
    m = 2*k+1
    whole = (1 << m)-1
    arc = lambda i, count: sum(1 << ((i+j) % m) for j in range(count))
    d, x, y, z = (1 << k)-1, 1 << k, 1 << (2*k), 1 << m
    left = [arc(i,k+1) for i in range(1,2*k)] + [d|x|y, d|x|z, d|y|z]
    right = [arc(i,k) for i in range(1,2*k+1)] + [whole, d|z, d|x|y|z]
    path = [arc(i*(k+1),k+1) for i in range(1,m-2)]
    l = path + [whole ^ d] + left[-3:]
    r = [whole ^ p for p in path] + [whole ^ (d|x),whole ^ (d|y)] + right[-3:]
    assert sorted(l) == sorted(left) and sorted(r) == sorted(right)
    return left, right, l, r


def on_path(bits, length):
    path = bits & ((1 << length)-1)
    core = bits >> length
    ans = 0
    if not path:
        box = BOX[64 + core]
    else:
        a = (path & -path).bit_length()-1
        b = length - path.bit_length()
        box = BOX[(a & 1) | ((b & 1) << 1) | (core << 2)]
        prev = a
        path &= path-1
        while path:
            cur = (path & -path).bit_length()-1
            if (cur-prev) % 2 == 0:
                ans |= 1 << (prev+1)
            prev = cur
            path &= path-1
    return ans | (box & 1) | ((box >> 1 & 1) << (length-1)) | ((box >> 2) << length)


def build(n):
    check_box()
    left, right, l, r = sides(n)
    ins = [left.index(t) for t in l]
    outs = [r.index(t) for t in right]
    def rearrange(x, order):
        return sum((x >> b & 1) << j for j,b in enumerate(order))
    f = [rearrange(on_path(rearrange(x, ins), n-4), outs) for x in range(1 << n)]
    check_map(n, left, right, f)
    return left, right, f


if __name__ == '__main__':
    for n in range(6,19,2):
        left, right, f = build(n)
        print(n, 'inputs',len(f),'edges', n * len(f)//2, 'OK')
