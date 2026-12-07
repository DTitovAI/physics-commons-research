import numpy as np


def scale(x, m, e=0.43, t=0.8):
    x2 = (x[:, None] >> 2 * np.arange(12)) & 3
    u = np.zeros(len(x))
    v = u.copy()
    for i in [0, 1]:
        for j in [0, 1]:
            for k in [0, 1]:
                a, b, c = x2[:, [4 * k + j, 4 * k + i + 2, 8 + 2 * i + j]].T
                r = (a == b) * 1 + (a == c) + (b == c)
                u += r == 3
                v += r == 1
    return np.exp((u - t * v) * e) / np.sqrt(m)
