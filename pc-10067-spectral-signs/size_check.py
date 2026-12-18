"""Check the input sizes and the order obstruction in comparison.md.
No coefficient table is expanded. Python 3.9+, standard library only.
"""
from math import prod


def parameters(m, n):
    assert 3 <= m <= n
    N = m*n
    r, p = (N-1) + 2*(N*(N-1)//2), 2*(m-1)+1
    D = max(2, n*(n-1)*(2*N+1), n*(2*N+3))
    L = (2*n+1)**p
    B = 4*n+3*p*(2*n)
    K_upper = 3+2*(L+1)*(L*B+1)
    assert r == N**2-1
    return N, r, p, D, L, B, K_upper


def verify_mask_range():
    for k, order in [(1, 1), (4, 8), (7, 343), (3, 7**80)]:
        Q = 1 << (2*k*order).bit_length()
        assert Q//2 <= 2*k*order < Q <= 4*k*order
        assert 2*(k-1)*order < Q


if __name__ == "__main__":
    N, r, p, D, L, B, K = parameters(3, 3)
    assert (N, r, p, D, L, B) == (9, 80, 5, 114, 16807, 102)
    assert L == prod([7]*5)
    # Degrees of b and h in Z alone. The other factors can only increase A.
    min_A = 2+1
    lower = (2*min_A+1)**r
    assert lower > 10**67
    assert (r+1)*(p+1)*(N+2) == 5346
    verify_mask_range()
    print("m = n = 3")
    print("N, r, p, D, L, Bi =", N, r, p, D, L, B)
    print("K upper bound =", K)
    print("M lower bound for this construction =", lower)
    print("Checked mask rounding inequalities on four sample sizes.")
    print("No full table or general elimination run.")
