"""All signed weight enumerators for the ternary quantum Golay code."""
from itertools import product
import json
from pathlib import Path
import numpy as np

N = 11
M = 3**10


def basis():
    # Dual ternary Golay generator: (x-1) times a quintic factor of x^11-1.
    generator = [1, 0, 1, 2, 2, 2, 1]
    classical = np.array([[0]*i + generator + [0]*(4-i) for i in range(5)], dtype=np.int16)
    assert not (classical @ classical.T % 3).any() and not (classical.sum(axis=1) % 3).any()
    zero = np.zeros_like(classical)
    stab = np.block([[classical, zero], [zero, classical]])
    logical = np.array([[1]*11 + [0]*11, [0]*11 + [2]*11])
    return np.vstack([stab, logical]).astype(np.int16)


def span(rows):
    words = np.zeros((1, rows.shape[1]), dtype=np.int8)
    for row in rows.astype(np.int8):
        words = np.stack([words, (words+row)%3, (words+2*row)%3], axis=1).reshape(-1, rows.shape[1])
    return words


def weights(words):
    return np.count_nonzero(words[:,:N] | words[:,N:], axis=1).astype(np.int8)


def fourier(values, digits):
    """Radix-three Fourier transform over Z[omega], with no floating arithmetic."""
    a = np.ascontiguousarray(values)
    b = np.zeros_like(a)
    for axis in range(digits):
        stride = 3**axis
        u, v = (z.reshape(-1, 3, stride) for z in (a,b))
        c, d = np.empty_like(u), np.empty_like(v)
        c[:,0], d[:,0] = u.sum(axis=1), v.sum(axis=1)
        c[:,1] = u[:,0]-v[:,1]+v[:,2]-u[:,2]
        d[:,1] = v[:,0]+u[:,1]-v[:,1]-u[:,2]
        c[:,2] = u[:,0]+v[:,1]-u[:,1]-v[:,2]
        d[:,2] = v[:,0]-u[:,1]+u[:,2]-v[:,2]
        a, b = c.ravel(), d.ravel()
    assert not b.any()  # indicator of a weight shell is invariant under negation
    return a


def ternary_digits(number, size):
    return [(number//3**i)%3 for i in reversed(range(size))]


def number(digits):
    value = 0
    for d in digits:
        value = 3*value+int(d)
    return value


def characters(rows):
    # For a physical displacement (x,z), store the covector [row,displacement].
    return np.concatenate([-rows[:,N:], rows[:,:N]], axis=1) % 3


def build_profiles():
    rows = basis()
    w = weights(span(rows))
    values = np.stack([fourier((w==k).astype(np.int32), 12) for k in range(N+1)], axis=1)
    fields = values.reshape(M, 9, N+1)
    sums = fields.sum(axis=1)
    assert not (sums%9).any()
    probabilities = (sums//9).astype(np.int32)
    assert np.array_equal(probabilities.sum(axis=0), [M]+[0]*N)
    both = np.concatenate([np.broadcast_to(probabilities[:,None,:], fields.shape), fields], axis=2)
    profiles, first, inverse, counts = np.unique(both.reshape(-1, 2*(N+1)), axis=0,
                                                  return_index=True, return_inverse=True, return_counts=True)
    ids = inverse.reshape(M,9)
    single_sites = []
    symplectic = characters(rows)
    for i in range(N):
        for x,z in product(range(3), repeat=2):
            if x or z:
                chi = (x*symplectic[:,i]+z*symplectic[:,N+i])%3
                single_sites.append(number(chi))
    pure_id, recovered_id = int(ids[0,0]), int(ids.flat[single_sites[0]])
    assert all(ids.flat[i]==recovered_id for i in single_sites)
    assert len({i//9 for i in single_sites})==88 and counts[recovered_id]==88
    assert counts[pure_id]==1 and len(profiles)==21
    menus, menu_counts = np.unique(np.sort(ids, axis=1), axis=0, return_counts=True)
    return {'single_site_profile':recovered_id,'zero_profile':pure_id,
            'syndrome_options':[{'profiles':m.tolist(),'syndromes':int(c)} for m,c in zip(menus,menu_counts)],
            'profiles':[{'D':p[:N+1].tolist(), 'F':p[N+1:].tolist(), 'count':int(c),
                         'representative':ternary_digits(int(i),12)} for p,i,c in zip(profiles,first,counts)]}

if __name__=='__main__':
    out=Path(__file__).with_name('profiles.json')
    out.write_text(json.dumps(build_profiles(), indent=1)+'\n')
    print('Verified 59049 syndromes, nine origins, 21 profiles, 88 distinct single-site recoveries.')
