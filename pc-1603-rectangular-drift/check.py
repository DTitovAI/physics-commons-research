"""Exact physical-edge trace. Run with Python 3, assertions enabled."""
from math import gcd


def edges(i, axis, p, q):
    # Physical x is scaled by 8p and y by 8q. Both speeds now have equal magnitude.
    period, first = (16*p, 12*p) if axis == 0 else (12*q, 10*q)
    k, t = divmod(i, 2)
    return k*period + t*first


def ray(p, q, nmax, offset=1):
    # x0 = 3/4, y0 = 1/2 + offset/(8q), m = p/q. Odd offsets avoid vertices.
    x0, y0 = 6*p, 4*q + offset
    x, y, i, j, u, v = x0, y0, 0, 0, 1, 1
    steps = length = count = events = bad = 0
    for n in range(1, nmax+1):
        residue = (8*p*n + y0 - x0) % (8*q)
        assert residue not in (0, 8*q - (4*p - 2*q))
        events += residue > 8*q - (4*p - 2*q)
        k, rem = divmod(y0 + 8*p*n, 8*q)
        assert rem not in (0, 2*q)
        if rem < 2*q:
            bad += 1
            assert bad <= 1
            continue
        bad = 0
        goal = x0 + 16*p*n
        while True:
            dx = u * (edges(i + int(u > 0), 0, p, q) - x)
            dy = v * (edges(j + int(v > 0), 1, p, q) - y)
            assert min(dx, dy) > 0 and dx != dy
            if u == 1 and 0 < goal-x < min(dx, dy):
                length += goal-x
                y += (goal-x)*v
                x = goal
                break
            t = min(dx, dy)
            x += t*u
            y += t*v
            length += t
            steps += 1
            assert steps < 20*(nmax+1)
            if dx < dy:
                i += u
                v = -v
            else:
                j += v
                u = -u
        assert (x, y, u, v) == (goal, 12*q*k + rem, 1, 1)
        assert length == 16*p*n + 4*q*k + 8*q*events
        assert steps == 2*n + 2*k + 4*events
        count += 1
    if offset == -1:
        assert (p, q, nmax) == (2, 3, 3)
        assert (x, y, length, steps, events) == (108, 83, 144, 14, 1)
        print("nested witness: X variation 9, refractions 14")
    return count, steps, events


if __name__ == "__main__":
    assert __debug__
    ray(2, 3, 3, -1)
    cases = [ray(p, q, 2*q) for q in range(3, 85) for p in range(1, q)
             if 2*p > q and 4*p < 3*q and gcd(p, q) == 1]
    print("rational slopes, good sections, edge crossings, nested intervals:",
          len(cases), *[sum(x) for x in zip(*cases)])
    print("endpoint, elapsed length and refraction count agree exactly")
