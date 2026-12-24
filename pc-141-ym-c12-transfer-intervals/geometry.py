# Python 3, standard library. Finite geometry and response controls.
from collections import Counter
from math import pi, sin, cos
import json


def walk(v, axis, length, edges):
    for _ in range(length):
        w = list(v)
        w[axis] += 1
        edges.append((v, axis))
        v = tuple(w)
    return v


def test(R):
    traffic, squares = Counter(), set()
    for i in range(R):
        for j in range(R):
            path, v, k = [], (0, 0, 0), 1
            while k < R:
                assert v == (2*k-2, i % k, j % k)
                for step in range(2*k):
                    if step == i % k and (i // k) % 2:
                        v = walk(v, 1, k, path)
                    if step == k+j % k and (j // k) % 2:
                        v = walk(v, 2, k, path)
                    v = walk(v, 0, 1, path)
                k *= 2
            v = walk(v, 0, 2+i, path)
            assert v == (2*R+i, i, j)
            assert len(path) == len(set(path))
            traffic.update(path)
            square = []
            u = walk(v, 0, 4*R, square)
            corner = walk(u, 1, 4*R, square)
            w = walk(v, 1, 4*R, square)
            assert walk(w, 0, 4*R, square) == corner
            assert len(set(square)) == 16*R
            assert not squares.intersection(square)
            squares.update(square)
            hit = [(x,y,z) for (x,y,z),axis in square
                   if axis == 0 and 3*R <= x < 6*R and -R < y < 2*R-1 and -R < z < 2*R-1]
            assert hit == [(x,i,j) for x in range(3*R,6*R)]
    assert not squares.intersection(traffic)
    assert len(squares) == 16*R**3
    cost = sum(n*n for n in traffic.values())
    assert cost <= 11*R**4
    return [R,len(squares),cost]


def main():
    cases = [test(2**k) for k in range(6)]
    n = 8192
    delta = 1/64
    for a in range(n):
        x = 2*pi*a/n
        assert max(abs(cos(x)),abs(cos(2*x))) >= .5-1e-14
        for r in (.5, .625, 1., 1.5, 2.):
            u = delta*r
            response = sum((sin(j*(x+u))-sin(j*x))**2 for j in (1,2))
            assert response >= delta**2/32
    print(json.dumps(dict(R_square_edges_sum_squared_load=cases,
                          two_sine_tests=n*5),sort_keys=True))


if __name__ == "__main__":
    main()
