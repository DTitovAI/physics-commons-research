"""Enclose the leading energy cost after relaxation of the eight ring charges."""

from fractions import Fraction as Q

from basin import hessian, positive_leading_minors


def matrix_bounds(intervals):
    """Integer matrices divided by den bound every symmetric matrix in the enclosure."""
    den = 10**20
    center = [[((x.lo + x.hi) * den) // 2 for x in row] for row in intervals]
    radius = max(
        sum(max(abs(Q(a, den) - x.lo), abs(x.hi - Q(a, den))) for a, x in zip(cr, row))
        for cr, row in zip(center, intervals)
    )
    padding = -(-(radius * den) // 1)
    lower = [row.copy() for row in center]
    upper = [row.copy() for row in center]
    for i in range(len(center)):
        lower[i][i] -= padding
        upper[i][i] += padding
    return lower, upper, den


def verify():
    H = hessian(10, Q(0), fix_frame=False)
    free = list(
        range(1, 16)
    )  # remove the first azimuthal tangent, keep both other types
    G = [[H[i][j] for j in free] for i in free]
    v = [H[i][16] + H[i][18] for i in free]
    c = H[16][16] + 2 * H[16][18] + H[18][18]
    assert positive_leading_minors(matrix_bounds(G)[0])
    matrix = [row + [cross] for row, cross in zip(G, v)] + [v + [c]]
    low, high, den = matrix_bounds(matrix)
    l, r = Q("0.27423998760"), Q("0.27423998761")
    assert (2 * l * den).denominator == (2 * r * den).denominator == 1
    low[-1][-1] -= int(2 * l * den)
    high[-1][-1] -= int(2 * r * den)
    assert positive_leading_minors(low)
    assert not positive_leading_minors(high)
    print("The relaxed tilt coefficient lies in (0.27423998760, 0.27423998761].")


if __name__ == "__main__":
    verify()
