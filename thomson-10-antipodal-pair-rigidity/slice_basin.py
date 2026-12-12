"""A rotation-balanced slice of the full twenty-coordinate tangent chart."""

from fractions import Fraction as Q

from basin import dot, hessian, points_and_frames, positive_leading_minors
from rings import compact


def rotation_coefficients(x, e):
    """Coefficients of w in x cross (sum_a e_a w_a)."""
    return tuple(
        compact(x[(i + 1) % 3] * e[(i + 2) % 3] - x[(i + 2) % 3] * e[(i + 1) % 3])
        for i in range(3)
    )


def certify(radius, margin):
    points, frames = points_and_frames(10, fix_frame=False)
    matrix = hessian(10, radius, fix_frame=False)
    a = [rotation_coefficients(x, e) for x, frame in zip(points, frames) for e in frame]
    assert len(a) == len(matrix) == 20
    for i in range(20):
        for j in range(20):
            matrix[i][j] += dot(a[i], a[j])
    den = 10**15
    center = [[((c.lo + c.hi) * den) // 2 for c in row] for row in matrix]
    error = max(
        sum(
            max(abs(Q(v, den) - c.lo), abs(c.hi - Q(v, den))) for v, c in zip(line, row)
        )
        for line, row in zip(center, matrix)
    )
    shift = -(-(error + margin) * den // 1)
    for i in range(20):
        center[i][i] -= shift
    return positive_leading_minors(center), error


if __name__ == "__main__":
    import sys

    radius = Q(sys.argv[1]) if len(sys.argv) > 1 else Q(1, 3000)
    ok, error = certify(radius, Q(1, 100))
    print(
        f"Radius {radius}, augmented Hessian > I/100: {ok}; "
        f"row error < {-(-error * 10**8 // 1)}/100000000."
    )
    if not ok:
        raise SystemExit(1)
