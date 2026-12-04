"""Generate two finite witnesses by optimizing ordered ternary trees on grid paths."""

import argparse
from pathlib import Path
import random

import numpy as np


def hilbert(side):
    result = []
    for distance in range(side * side):
        x = y = 0
        step, t = 1, distance
        while step < side:
            rx = (t // 2) & 1
            ry = (t ^ rx) & 1
            if ry == 0:
                if rx:
                    x, y = step - 1 - x, step - 1 - y
                x, y = y, x
            x += step * rx
            y += step * ry
            t //= 4
            step *= 2
        result.append((y, x))
    return result


def tiled_snake(side, width):
    result = []
    for band, start in enumerate(range(0, side, width)):
        cols = list(range(side))
        if band % 2:
            cols.reverse()
        for j, col in enumerate(cols):
            rows = list(range(start, min(start + width, side)))
            if j % 2:
                rows.reverse()
            result.extend((row, col) for row in rows)
    return result


def terminal_order(path, side, chunk, stagger):
    order = []
    for offset in range(0, len(path), chunk):
        group = path[offset:offset + chunk]
        for phase, seq in [(0, group), (1, reversed(group))]:
            for row, col in seq:
                kind = phase ^ ((row + col) % 2 if stagger else 0)
                order.append(2 * (row * side + col) + kind)
    return order + [2 * side * side]


def demand_graph(side):
    """Single spin; doubled on-site demand accounts also for the quartic."""
    count = 2 * side * side
    graph = [[] for _ in range(count + 1)]

    def edge(u, v, weight):
        graph[u].append((v, weight))
        graph[v].append((u, weight))

    for site in range(side * side):
        row, col = divmod(site, side)
        edge(2 * site, 2 * site + 1, 2)
        for target in ([site + 1] if col + 1 < side else []) + (
                [site + side] if row + 1 < side else []):
            for kind in (0, 1):
                edge(2 * site + kind, 2 * target + 1 - kind, 1)
    return graph


def optimal_tree(order, graph):
    # Every crossing of an interval contributes one tree edge to a demand path.
    size = len(order)
    position = {vertex: i for i, vertex in enumerate(order)}
    cuts = np.zeros((size, size + 1), dtype=np.int32)
    for stop, vertex in enumerate(order, 1):
        gains = np.full(stop, sum(w for _, w in graph[vertex]), dtype=np.int32)
        for neighbor, weight in graph[vertex]:
            at = position[neighbor]
            if at < stop - 1:
                gains[:at + 1] -= 2 * weight
        cuts[:stop, stop] = cuts[:stop, stop - 1] + gains

    # Odd intervals are one full subtree. Even intervals are a forest of two.
    costs = np.zeros((size + 1, size + 1), dtype=np.int32)
    splits = np.zeros_like(costs)
    for length in range(1, size + 1):
        starts = np.arange(size - length + 1)
        stops = starts + length
        if length == 1:
            costs[starts, stops] = cuts[starts, stops]
            continue
        middles = starts[:, None] + np.arange(1, length, 2)
        choices = costs[starts[:, None], middles] + costs[middles, stops[:, None]]
        best_indices = choices.argmin(axis=1)
        splits[starts, stops] = middles[starts, best_indices]
        costs[starts, stops] = choices[starts, best_indices]
        if length % 2:
            costs[starts, stops] += cuts[starts, stops]

    def reconstruct(left, right):
        if right == left + 1:
            return order[left]
        first = int(splits[left, right])
        second = int(splits[first, right])
        return (reconstruct(left, first), reconstruct(first, second),
                reconstruct(second, right))

    demand_weight = sum(w for edges in graph for _, w in edges) // 2
    return 2 * (int(costs[0, size]) - demand_weight), reconstruct(0, size)


def strings_from_tree(tree, side):
    count = side * side
    labels = {}
    next_qubit = 0

    def visit(node, word):
        nonlocal next_qubit
        if isinstance(node, int):
            labels[node] = "".join(word)
            return
        index = next_qubit
        next_qubit += 1
        for letter, child in zip("XYZ", node):
            word[index] = letter
            visit(child, word)
        word[index] = "I"

    visit(tree, ["I"] * count)
    assert next_qubit == count and len(labels) == 2 * count + 1
    # The unused terminal anticommutes with all real terminals of the first spin.
    parity = labels[2 * count]
    identity = "I" * count
    return [labels[2 * site + k] + identity if spin == 0
            else parity + labels[2 * site + k]
            for site in range(count) for spin in (0, 1) for k in (0, 1)]


def refine_order(order, graph, cost, tree, seed):
    rng = random.Random(seed)
    best = (cost, tree, order)
    sites = (len(order) - 1) // 2
    for restart in range(5):
        value, _, current = best
        for step in range(220):
            trial = current.copy()
            first = rng.randrange(sites - 1)
            last = min(sites, first + rng.choice((1, 2, 3, 4, 6, 8)))
            start, stop = 2 * first, 2 * last
            action = rng.randrange(4)
            if action == 0:
                trial[start:stop] = reversed(trial[start:stop])
            elif action == 1:
                trial[start:stop:2], trial[start + 1:stop:2] = (
                    trial[start + 1:stop:2], trial[start:stop:2])
            elif action == 2:
                pivot = 2 * rng.randrange(first, last)
                trial[start:stop] = trial[pivot:stop] + trial[start:pivot]
            else:
                a, b = rng.randrange(start, stop), rng.randrange(start, stop)
                trial[a], trial[b] = trial[b], trial[a]
            if trial == current:
                continue
            candidate, new_tree = optimal_tree(trial, graph)
            if candidate < best[0]:
                best = (candidate, new_tree, trial)
            if candidate <= value or (restart and step < 16 and candidate <= value + 4):
                value, current = candidate, trial
    return best[:2]


def refine_tree(graph, tree, cost):
    size = len(graph)
    adjacency = np.zeros((size, size), dtype=np.int32)
    for i, edges in enumerate(graph):
        for j, w in edges:
            adjacency[i, j] = w
    while True:
        paths, order = {}, []

        def collect(node, path):
            if isinstance(node, int):
                paths[node] = path
                order.append(node)
            else:
                for branch, child in enumerate(node):
                    collect(child, path + (branch,))

        collect(tree, ())
        distance = np.zeros_like(adjacency)
        for i in range(size):
            for j in range(i):
                common = 0
                for u, v in zip(paths[i], paths[j]):
                    if u != v:
                        break
                    common += 1
                distance[i, j] = distance[j, i] = len(paths[i]) + len(paths[j]) - 2 * common - 1
        label = np.arange(size)
        while True:
            incident = np.zeros_like(distance)
            for i, edges in enumerate(graph):
                for j, w in edges:
                    incident[i] += w * distance[j]
            diag = np.diag(incident)
            delta = incident + incident.T - diag[:, None] - diag[None, :] + 2 * adjacency * distance
            i, j = np.unravel_index(delta.argmin(), delta.shape)
            if delta[i, j] >= 0:
                break
            distance[[i, j]] = distance[[j, i]]
            distance[:, [i, j]] = distance[:, [j, i]]
            label[[i, j]] = label[[j, i]]
        # label maps current terminal to its original position.
        positions = np.argsort(label)
        new_order = [int(positions[i]) for i in order]
        value, updated = optimal_tree(new_order, graph)
        if value >= cost:
            return cost, tree
        cost, tree = value, updated


def optimize_two_qubit_steps(words, side, neutral_rounds=0, escape_rounds=0):
    """Two-qubit Clifford descent with optional neutral or uphill perturbations."""
    count = side * side
    terms = []
    for site in range(count):
        row, col = divmod(site, side)
        modes = tuple(4 * site + j for j in range(4))
        terms.extend((modes[:2], modes[2:], modes))
        neighbors = ([site + 1] if col + 1 < side else []) + (
            [site + side] if row + 1 < side else [])
        for target in neighbors:
            for j in range(4):
                terms.append((4 * site + j, 4 * target + (j ^ 1)))
    # Track both the Majorana columns and their parity on the Hamiltonian terms.
    columns, images = [], []
    for qubit in range(2 * count):
        axes = [sum(1 << i for i, word in enumerate(words) if word[qubit] in chars)
                for chars in ("XY", "ZY")]
        columns.append(axes)
        images.append([sum(1 << j for j, term in enumerate(terms)
                           if sum((axis >> i) & 1 for i in term) % 2)
                       for axis in axes])

    pairs = [(i, j) for j in range(2 * count) for i in range(j)]
    rng = random.Random(451)
    rng.shuffle(pairs)
    neutral_left = 0
    uphill = False
    best_cost = sum((a | b).bit_count() for a, b in images)
    best_columns, best_images = columns.copy(), images.copy()
    while True:
        modified = False
        for q, r in pairs:
            qa, qb = images[q]
            ra, rb = images[r]
            left, right = (qa, qb, qa ^ qb), (ra, rb, ra ^ rb)
            if not (qa | qb) & (ra | rb):
                continue
            weights_q = [a.bit_count() for a in left]
            weights_r = [b.bit_count() for b in right]
            best_delta, pivot = 0, None
            neutral = []
            moves_up = []
            for i, a in enumerate(left):
                for j, b in enumerate(right):
                    u, v = (i + 1) % 3, (i + 2) % 3
                    x, y = (j + 1) % 3, (j + 2) % 3
                    delta = ((left[u] ^ b).bit_count() + (left[v] ^ b).bit_count()
                             + (right[x] ^ a).bit_count() + (right[y] ^ a).bit_count()
                             - weights_q[u] - weights_q[v] - weights_r[x] - weights_r[y])
                    if delta < best_delta:
                        best_delta, pivot = delta, (i, j)
                    elif neutral_left and delta == 0 and a and b and a != b:
                        neutral.append((i, j))
                    elif neutral_left and uphill and 0 < delta <= 4 and a and b and a != b:
                        moves_up.append((i, j))
            if pivot is None and neutral_left:
                if moves_up and (not neutral or rng.random() < 0.35):
                    pivot = rng.choice(moves_up)
                elif neutral:
                    pivot = rng.choice(neutral)
                if pivot is not None:
                    neutral_left -= 1
            if pivot is None:
                continue
            i, j = pivot
            for table in (columns, images):
                c, d = table[q]
                e, f = table[r]
                p, h = (c, d, c ^ d)[i], (e, f, e ^ f)[j]
                table[q] = [c ^ (h if i != 0 else 0), d ^ (h if i != 1 else 0)]
                table[r] = [e ^ (p if j != 0 else 0), f ^ (p if j != 1 else 0)]
            modified = True
        current_cost = sum((a | b).bit_count() for a, b in images)
        if current_cost < best_cost:
            best_cost, best_columns, best_images = current_cost, columns.copy(), images.copy()
        if not modified:
            if neutral_rounds:
                neutral_rounds -= 1
                neutral_left = 12
            elif escape_rounds:
                escape_rounds -= 1
                neutral_left = 8
                uphill = True
                if current_cost > best_cost:
                    columns, images = best_columns.copy(), best_images.copy()
            else:
                break
            rng.shuffle(pairs)
    cost, columns = best_cost, best_columns
    encoded = ["".join("IXZY"[((a >> i) & 1) + 2 * ((b >> i) & 1)]
                       for a, b in columns) for i in range(4 * count)]
    return cost, encoded


def build(side, dest):
    graph = demand_graph(side)
    paths = [("hilbert", hilbert(side))]
    paths.extend((f"bands-{w}", tiled_snake(side, w)) for w in (1, 2, 3, 4))
    best = None
    for name, path in paths:
        for chunk in (1, 2, 4):
            for stagger in (False, True):
                order = terminal_order(path, side, chunk, stagger)
                cost, tree = optimal_tree(order, graph)
                if best is None or cost < best[0]:
                    best = (cost, name, chunk, stagger, tree, order)
    cost, name, chunk, stagger, tree, order = best
    seeds = (1459, 129, 310, 1123, 72, 16, 961, 487, 794, 745) if side == 8 else (None,)
    witness = None
    for seed in seeds:
        value, candidate = (refine_order(order, graph, cost, tree, seed)
                            if seed is not None else (cost, tree))
        value, candidate = refine_tree(graph, candidate, value)
        value, words = optimize_two_qubit_steps(strings_from_tree(candidate, side), side)
        if witness is None or value < witness[0]:
            witness = (value, words)
    cost, words = witness
    if side == 8:
        cost, words = optimize_two_qubit_steps(words, side, neutral_rounds=80, escape_rounds=140)
    out = dest / f"majoranas_L{side}.txt"
    out.write_text("\n".join(words) + "\n", encoding="ascii")
    print(f"L={side}  cost={cost}  order={name}  chunk={chunk}  stagger={stagger}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    for lattice_size in (8, 16):
        build(lattice_size, args.directory)
