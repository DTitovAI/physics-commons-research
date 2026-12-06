"""Verify the follow-up lower bound for the open square Hubbard encoding.

Run with Python 3.10+, NumPy and SciPy. The flow network uses the physical
Majorana labels directly. The cut verification does not enumerate low masks.
"""

import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow

from verify_bound import Grid, contains, gauges, geometric_spaces, mask_cost, single_spin, theorem


def terminal_sites(side):
    inner_ends = {1, side - 2}
    return [r * side + c for r in range(1, side - 1) for c in range(1, side - 1)
            if not (r in inner_ends and c in inner_ends)]


class SpinNetwork:
    """One physical spin with capacity-one hopping and capacity-two rungs."""

    def __init__(self, side, sites):
        size = side * side
        self.source = 2 * size
        self.sink = self.source + 1
        arcs = []

        def undirected(a, b, capacity):
            arcs.extend([(a, b, capacity), (b, a, capacity)])

        for site in range(size):
            r, c = divmod(site, side)
            undirected(2 * site, 2 * site + 1, 2)
            neighbors = []
            if r + 1 < side:
                neighbors.append(site + side)
            if c + 1 < side:
                neighbors.append(site + 1)
            for neighbor in neighbors:
                for kind in (0, 1):
                    undirected(2 * site + kind, 2 * neighbor + (1 - kind), 1)

        # Keep an address for each auxiliary arc, including inactive zeroes.
        for site in sites:
            arcs.extend([(self.source, 2 * site, 0), (2 * site, self.sink, 0)])
        rows, cols, values = zip(*arcs)
        shape = (self.sink + 1, self.sink + 1)
        self.graph = csr_matrix((np.array(values, dtype=np.int32), (rows, cols)), shape=shape)
        self.source_arc = {}
        self.sink_arc = {}
        for row in [self.source, *(2 * site for site in sites)]:
            for offset in range(self.graph.indptr[row], self.graph.indptr[row + 1]):
                col = self.graph.indices[offset]
                if row == self.source:
                    self.source_arc[col // 2] = offset
                elif col == self.sink:
                    self.sink_arc[row // 2] = offset

    def pair_flow(self, sources, sinks):
        addresses = [*(self.source_arc[i] for i in sources),
                     *(self.sink_arc[i] for i in sinks)]
        # Isolating the two nonadjacent interior sources costs twelve.
        self.graph.data[addresses] = 13
        try:
            return int(maximum_flow(self.graph, self.source, self.sink).flow_value)
        finally:
            self.graph.data[addresses] = 0


def verify_cuts(side, sites):
    # Any cut separating at least two terminals on each side leaves two of
    # three fixed anchors together. Test all source pairs on the other side.
    inner_corner = side + 1
    network = SpinNetwork(side, [*sites, inner_corner])
    anchors = [sites[0], sites[len(sites) // 2], sites[-1]]
    checks = 0
    for sinks in combinations(anchors, 2):
        available = [site for site in sites if site not in sinks]
        for sources in combinations(available, 2):
            flow = network.pair_flow(sources, sinks)
            if flow != 12:
                raise AssertionError((side, sources, sinks, flow))
            checks += 1
    assert checks == 3 * comb(len(sites) - 2, 2)

    # Restoring a discarded inner corner admits a cut of size ten around a
    # 2-by-3 corner rectangle in both layers. The network must detect it.
    sources = (inner_corner, side + 2)
    sinks = ((side - 2) * side + side - 3, (side - 3) * side + side - 2)
    corner_flow = network.pair_flow(sources, sinks)
    assert corner_flow == 10
    return dict(tested_pairs=checks, minimum_capacity=12,
                restored_corner_capacity=corner_flow)


def splitting(bits, count):
    ones = bits.bit_count()
    return min(ones, count - ones) >= 2


def selected_layer_mask(grid, sites):
    mask = 0
    for site in sites:
        row, column = divmod(site, grid.side)
        layer = (row + column) % 2
        mask |= 1 << (layer * grid.size + site)
    return mask


def small_rank_control():
    # All unordered anticommuting four- and five-element sets of physical
    # Paulis on two qubits, without phases. Use the physical Pauli form.
    def anticommute(a, b):
        return (((a & 3) & (b >> 2)) ^ ((a >> 2) & (b & 3))).bit_count() % 2

    out = {}
    for count in (4, 5):
        checked = 0
        minimum = 6
        for rows in combinations(range(1, 16), count):
            if not all(anticommute(a, b) for a, b in combinations(rows, 2)):
                continue
            splitting_axes = 0
            for q in range(2):
                x = sum(((row >> q) & 1) << j for j, row in enumerate(rows))
                z = sum(((row >> (q + 2)) & 1) << j for j, row in enumerate(rows))
                splitting_axes += sum(splitting(a, count) for a in (x, z, x ^ z))
            assert splitting_axes >= count - 2
            minimum = min(minimum, splitting_axes)
            checked += 1
        assert checked > 0
        out[count] = dict(families=checked, minimum_splitting_axes=minimum)
    return out


def singleton_control(grid):
    spaces = geometric_spaces(grid)
    thresholds = [(4, 5), (5, 5), (6, 6), (7, 7), (8, 8), (9, 9)]
    assert all(contains(spaces[key], element) for _, key in thresholds
               for element in gauges(grid))
    histogram = Counter()
    # All four kernel lifts have the same cost and containing-space membership.
    for index in range(4 * grid.size):
        axis = 1 << index
        cost = mask_cost(grid, axis)
        exceptional_at = sum(cost <= t and not contains(spaces[key], axis)
                             for t, key in thresholds)
        histogram[exceptional_at] += 1
    assert max(histogram) <= 4
    return dict(sorted(histogram.items()))


def witness_control(grid, sites, one_spin_mask, submission):
    words = (submission / f"majoranas_L{grid.side}.txt").read_text().splitlines()
    assert len(words) == 4 * grid.size
    qubits = 2 * grid.size
    assert all(len(w) == qubits and set(w) <= set("IXYZ") for w in words)
    masks = (one_spin_mask, one_spin_mask << (2 * grid.size))

    slots = []
    for site in range(grid.size):
        r, c = divmod(site, grid.side)
        for spin in (0, 1):
            for kind in (0, 1):
                layer = 2 * spin + (kind ^ ((r + c) % 2))
                slots.append(layer * grid.size + site)
    split_counts = [0, 0]
    axis_sum = truncated = excess = 0
    for q in range(qubits):
        x = sum(1 << slot for slot, w in zip(slots, words) if w[q] in "XY")
        z = sum(1 << slot for slot, w in zip(slots, words) if w[q] in "YZ")
        for a in (x, z, x ^ z):
            weight = mask_cost(grid, a)
            indicators = [splitting(a & mask, len(sites)) for mask in masks]
            for spin, indicator in enumerate(indicators):
                split_counts[spin] += indicator
            assert max(0, weight - 10) >= 2 * sum(indicators)
            axis_sum += weight
            truncated += min(10, weight)
            excess += max(0, weight - 10)
    assert min(split_counts) >= len(sites) - 2
    assert truncated >= 2 * (theorem(grid.side) + 12)
    assert axis_sum % 2 == 0 and axis_sum == truncated + excess
    return dict(cost=axis_sum // 2, splitting_axes=split_counts,
                truncated_axis_sum=truncated, excess_axis_sum=excess)


def evaluate(side, submission):
    if side < 6:
        raise ValueError("The geometric proof assumes side >= 6")
    sites = terminal_sites(side)
    grid = Grid(side)
    assert len(sites) == side * (side - 4)
    one_spin_mask = selected_layer_mask(grid, sites)
    low_masks = single_spin(grid, 11)
    assert all(not splitting(a & one_spin_mask, len(sites)) for a in low_masks)
    lower = theorem(side) + 12 + 2 * (len(sites) - 2)
    assert lower == 30 * side**2 - 40 * side - 12
    result = dict(side=side, terminals_per_spin=len(sites), old_lower=theorem(side),
                  new_lower=lower, flows=verify_cuts(side, sites),
                  one_spin_classes_through_eleven=len(low_masks),
                  singleton_threshold_counts=singleton_control(grid))
    if side in (8, 16):
        result["explicit_encoding"] = witness_control(grid, sites, one_spin_mask, submission)
        assert result["explicit_encoding"]["cost"] >= lower
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sides", type=int, nargs="+", default=[6, 7, 8, 16])
    parser.add_argument("--submission", type=Path, default=Path(__file__).parent / "submission")
    args = parser.parse_args()
    print(json.dumps(dict(rank_control=small_rank_control(),
                          grids=[evaluate(side, args.submission) for side in args.sides]), indent=2))
