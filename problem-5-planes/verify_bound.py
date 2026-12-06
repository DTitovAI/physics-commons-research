"""Exact low-cost mask enumeration and symplectic dimension bounds, Python 3.10+."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path
import random


class Grid:
    def __init__(self, side):
        self.side = side
        self.size = side * side
        self.full = (1 << self.size) - 1
        self.right = sum(1 << (r * side + side - 1) for r in range(side))
        self.left = self.right >> (side - 1)

    def cut(self, a):
        vertical = (a ^ (a >> self.side)) & (self.full >> self.side)
        horizontal = (a ^ (a >> 1)) & (self.full ^ self.right)
        return vertical.bit_count() + horizontal.bit_count()

    def neighbors(self, a):
        return ((((a & ~self.right) << 1) | ((a & ~self.left) >> 1)
                 | (a << self.side) | (a >> self.side)) & self.full)

    def minority_cuts(self, cap):
        # If cut < L, there is a constant row and a constant column of the
        # same color. All other-color vertices lie in r rows and c columns,
        # with r+c <= cap. Thus each of their components has <= cap^2/4 sites.
        if self.side <= cap:
            if self.size > 16:
                raise ValueError("This small-side control needs at most 16 sites")
            return {a for a in range(1 << self.size)
                    if a.bit_count() <= self.size // 2 and self.cut(a) <= cap}
        current = {1 << i for i in range(self.size)}
        connected = []
        for volume in range(1, cap * cap // 4 + 1):
            connected.extend((a, self.cut(a)) for a in current if self.cut(a) <= cap)
            if volume == cap * cap // 4:
                break
            following = set()
            for a in current:
                frontier = self.neighbors(a) & ~a
                while frontier:
                    bit = frontier & -frontier
                    following.add(a | bit)
                    frontier ^= bit
            current = following
        # Non-touching components have additive perimeters.
        connected.sort(key=lambda item: item[1])
        result = {0}

        def extend(start, selected, forbidden, available):
            for i in range(start, len(connected)):
                a, perimeter = connected[i]
                if perimeter > available:
                    break
                if a & forbidden:
                    continue
                combined = selected | a
                result.add(combined)
                if available - perimeter >= 2:
                    extend(i + 1, combined, forbidden | a | self.neighbors(a),
                           available - perimeter)

        extend(0, 0, 0, cap)
        return result


def single_spin(grid, threshold):
    """Both layers modulo a simultaneous flip, with projected cost <= threshold."""
    cap = threshold // 2
    small_cuts = grid.minority_cuts(cap)
    d_candidates = {0}
    for size in range(1, threshold // 2 + 1):
        cut_limit = threshold - 2 * size
        if size <= 2 or cut_limit > cap:
            # With thresholds <= 11, only singles and pairs use this branch.
            candidates = (sum(1 << i for i in sites)
                          for sites in combinations(range(grid.size), size))
        else:
            candidates = (a for part in small_cuts for a in (part, grid.full ^ part)
                          if a.bit_count() == size)
        d_candidates.update(d for d in candidates if grid.cut(d) <= cut_limit)

    codes = {}
    for a in small_cuts:
        perimeter = grid.cut(a)
        for d in d_candidates:
            b = a ^ d
            both_cuts = perimeter + grid.cut(b)
            if both_cuts + 2 * d.bit_count() > threshold:
                continue
            for left, right in ((a, b), (b, a)):
                if left & 1:
                    left, right = grid.full ^ left, grid.full ^ right
                codes[left | (right << grid.size)] = (both_cuts, d)
    return codes


def paired_codes(grid, cap):
    codes = single_spin(grid, cap)
    groups = defaultdict(list)
    for a, (h, d) in codes.items():
        groups[h, d.bit_count()].append((a, d))
    step = 2 * grid.size
    for (ha, da), first in groups.items():
        for (hb, db), second in groups.items():
            if ha + hb + 2 * max(da, db) > cap:
                continue
            for a, d in first:
                for b, e in second:
                    w = ha + hb + 2 * (d | e).bit_count()
                    if w <= cap:
                        yield w, a | (b << step)


def add_to_basis(basis, vector):
    while vector:
        pivot = vector.bit_length() - 1
        if pivot not in basis:
            basis[pivot] = vector
            return
        vector ^= basis[pivot]


def contains(basis, vector):
    while vector:
        row = basis.get(vector.bit_length() - 1)
        if row is None:
            return False
        vector ^= row
    return True


def form(a, b):
    return ((a & b).bit_count() + (a.bit_count() & b.bit_count() & 1)) & 1


def restricted_rank(basis):
    rows = list(basis.values())
    gram_basis = {}
    for a in rows:
        add_to_basis(gram_basis, sum(form(a, b) << i for i, b in enumerate(rows)))
    rank = len(gram_basis)
    assert rank % 2 == 0
    return rank


def gauges(grid):
    spin = (1 << (2 * grid.size)) - 1
    return (0, spin, spin << (2 * grid.size), spin | (spin << (2 * grid.size)))


def theorem(side):
    return 28 * side * side - 32 * side - 20


def geometric_spaces(grid):
    corner = [r * grid.side + c for r in (0, grid.side - 1)
              for c in (0, grid.side - 1)]
    boundary_distance = [min(r, c, grid.side - r - 1, grid.side - c - 1)
                         for r in range(grid.side) for c in range(grid.side)]
    boundary = [i for i, v in enumerate(boundary_distance) if v == 0]
    two_rings = [i for i, v in enumerate(boundary_distance) if v <= 1]
    corner_mask = sum(1 << i for i in corner)
    near = grid.neighbors(corner_mask) | corner_mask
    corner_neighborhood = [i for i in range(grid.size) if (near >> i) & 1]
    base = list(gauges(grid))

    def singles(i):
        return [1 << (layer * grid.size + i) for layer in range(4)]

    def pairs(sites):
        return [v for i in sites for a, b, c, d in [singles(i)] for v in (a | b, c | d)]

    def free(sites):
        return [v for i in sites for v in singles(i)]

    all_pairs = pairs(range(grid.size))
    generators = {
        3: base,
        5: base + pairs(corner),
        6: base + pairs(boundary) + [singles(i)[0] | singles(i)[2] for i in corner],
        7: base + pairs(boundary) + free(corner_neighborhood),
        8: all_pairs + free(boundary),
        9: all_pairs + free(two_rings),
    }
    result = {}
    for w, vectors in generators.items():
        basis = {}
        for v in vectors:
            add_to_basis(basis, v)
        result[w] = basis
    return result


def rectangle_check(grid):
    """Independently list all minority layers of perimeter <=4 via occupied rows/columns."""
    output = {0}
    for height in range(1, 4):
        for width in range(1, 5 - height):
            patterns = []
            for bits in range(1, 1 << (height * width)):
                points = [divmod(i, width) for i in range(height * width) if (bits >> i) & 1]
                if len({r for r, _ in points}) == height and len({c for _, c in points}) == width:
                    patterns.append(points)
            for rows in combinations(range(grid.side), height):
                for cols in combinations(range(grid.side), width):
                    for points in patterns:
                        a = sum(1 << (rows[r] * grid.side + cols[c]) for r, c in points)
                        if grid.cut(a) <= 4:
                            output.add(a)
    assert grid.minority_cuts(4) == output
    return len(output)


def counts(grid, threshold):
    q = 2 * grid.size
    kernel = gauges(grid)
    # The canonical representative has its first bit of the first layer
    # of each spin zero. Determine its singleton label, if any.
    singletons = {min((1 << j) ^ k for k in kernel
                      if not (((1 << j) ^ k) & (1 | (1 << q)))): j
                  for j in range(2 * q)}
    by_weight = defaultdict(list)
    spaces = geometric_spaces(grid)
    for w, a in paired_codes(grid, threshold):
        by_weight[w].append(a)
        if w <= 9 and a not in singletons:
            index = next(t for t in spaces if w <= t)
            assert contains(spaces[index], a)
    basis = {}
    for k in kernel:
        add_to_basis(basis, k)
    pending = set()
    table = []
    for w in range(threshold + 1):
        for a in by_weight[w]:
            if a in singletons:
                pending.add(singletons[a])
            else:
                add_to_basis(basis, a)
        rank = restricted_rank(basis)
        outside_spins = {i // q for i in pending if not contains(basis, 1 << i)}
        cap = min(3 * q, len(basis) + rank // 2 + 4 * len(outside_spins))
        table.append(dict(weight=w, new_cosets=len(by_weight[w]), dimension=len(basis),
                          symplectic_rank=rank, singleton_spins=len(outside_spins),
                          max_axes=cap))
    # Each integer w equals the sum of its threshold indicators for t >= 0.
    double_bound = sum(3 * q - row["max_axes"] for row in table)
    analytic_caps = []
    for t in range(10):
        index = next(w for w in spaces if t <= w)
        space = spaces[index]
        analytic_caps.append(len(space) + restricted_rank(space) // 2 + (8 if t >= 4 else 0))
    assert sum(3 * q - v for v in analytic_caps) == 2 * theorem(grid.side)
    return dict(L=grid.side, threshold=threshold, cosets=sum(map(len, by_weight.values())),
                analytic_lower=theorem(grid.side), enumerated_lower=(double_bound + 1) // 2,
                counts=table, geometric_caps=analytic_caps, grid_cut_control=rectangle_check(grid))


def direct_terms(grid):
    """Build term masks in gauge-layer order directly from the physical Hamiltonian."""
    def bit(site, spin, kind):
        row, col = divmod(site, grid.side)
        layer = kind ^ ((row + col) % 2)
        return 1 << ((2 * spin + layer) * grid.size + site)

    terms = []
    for site in range(grid.size):
        row, col = divmod(site, grid.side)
        number = [bit(site, s, 0) | bit(site, s, 1) for s in (0, 1)]
        terms.extend([*number, number[0] | number[1]])
        targets = ([site + 1] if col + 1 < grid.side else []) + (
            [site + grid.side] if row + 1 < grid.side else [])
        for neighbor in targets:
            terms.extend(bit(site, s, k) | bit(neighbor, s, 1 - k)
                         for s in (0, 1) for k in (0, 1))
    return terms


def mask_cost(grid, a):
    layers = [(a >> (i * grid.size)) & grid.full for i in range(4)]
    mismatch = (layers[0] ^ layers[1]) | (layers[2] ^ layers[3])
    return sum(grid.cut(layer) for layer in layers) + 2 * mismatch.bit_count()


def controls(threshold):
    small = Grid(2)
    terms = direct_terms(small)
    canonical = 1 | (1 << (2 * small.size))
    exact = {}
    for a in range(1 << (4 * small.size)):
        cost = sum((a & term).bit_count() % 2 for term in terms)
        assert mask_cost(small, a) == cost
        if cost <= threshold and not a & canonical:
            exact[a] = cost
    assert {a: w for w, a in paired_codes(small, threshold)} == exact
    medium = Grid(3)
    # Try one representative of each simultaneous-complement pair.
    single = {}
    for a in range(0, 1 << (2 * medium.size), 2):
        p, q = a & medium.full, a >> medium.size
        h, d = medium.cut(p) + medium.cut(q), p ^ q
        if h + 2 * d.bit_count() <= threshold:
            single[a] = (h, d)
    assert single_spin(medium, threshold) == single
    return dict(all_two_spin_masks_L2=1 << (4 * small.size),
                low_cosets_L2=len(exact), canonical_one_spin_masks_L3=1 << 17,
                low_one_spin_L3=len(single))


def check_witness(grid, directory):
    words = (directory / f"majoranas_L{grid.side}.txt").read_text().splitlines()
    terms = direct_terms(grid)
    data = []
    for site in range(grid.size):
        row, col = divmod(site, grid.side)
        for spin in (0, 1):
            for kind in (0, 1):
                slot = (2 * spin + (kind ^ ((row + col) % 2))) * grid.size + site
                data.append((slot, words[4 * site + 2 * spin + kind]))
    columns = [[sum(1 << j for j, word in data if word[i] in letters)
                for letters in ("XY", "YZ")] for i in range(2 * grid.size)]
    axes = [a for p, q in columns for a in (p, q, p ^ q)]
    weights = [mask_cost(grid, a) for a in axes]
    rng = random.Random(145)
    for a in rng.sample(axes, 24) + [rng.getrandbits(4 * grid.size) for _ in range(12)]:
        assert mask_cost(grid, a) == sum((term & a).bit_count() % 2 for term in terms)
    assert all(form(a, b) == (i // 2 == j // 2 and i != j)
               for i, a in enumerate(x for pair in columns for x in pair)
               for j, b in enumerate(x for pair in columns for x in pair))
    assert sum(weights) % 2 == 0
    return dict(cost=sum(weights) // 2, histogram=dict(sorted(Counter(weights).items())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threshold", type=int, choices=(9, 10, 11), default=11)
    parser.add_argument("--submission", type=Path, default=Path(__file__).parent / "submission")
    args = parser.parse_args()
    output = dict(controls=controls(args.threshold), sizes=[])
    for side in (8, 16):
        grid = Grid(side)
        result = counts(grid, args.threshold)
        result["witness"] = check_witness(grid, args.submission)
        # The thresholds must also bound the actual observed physical axes.
        for entry in result["counts"]:
            observed = sum(v for w, v in result["witness"]["histogram"].items()
                           if w <= entry["weight"])
            assert observed <= entry["max_axes"]
        assert result["analytic_lower"] <= result["enumerated_lower"] <= result["witness"]["cost"]
        output["sizes"].append(result)
    print(json.dumps(output, indent=2))
