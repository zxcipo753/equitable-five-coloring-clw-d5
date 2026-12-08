#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Finite checks for The Chen-Lih-Wu conjecture for maximum degree five.

Run with Python 3.8 or newer. Vertices have consecutive integer labels.
Certificates encode a color for each vertex, in increasing vertex order.
"""
import os

os.environ["OMP_NUM_THREADS"] = "1"

import argparse
import json
from collections import Counter, namedtuple
from itertools import combinations, permutations, product
from pathlib import Path
from tempfile import NamedTemporaryFile


def require(ok, message):
    if not ok:
        raise ValueError(message)


def graph(n, edges=()):
    g = {v: set() for v in range(n)}
    for x, y in edges:
        join(g, x, y)
    return g


def join(g, x, y):
    require(x != y, "loop in graph")
    g[x].add(y)
    g[y].add(x)


def induced(g, vertices):
    vertices = set(vertices)
    return {v: g[v] & vertices for v in vertices}


def class_map(classes):
    colors = {}
    for c, vertices in enumerate(classes, 1):
        for v in vertices:
            require(v not in colors, "overlapping color classes")
            colors[v] = c
    return colors


def proper(g, colors):
    require(g.keys() <= colors.keys(), "missing vertex in coloring")
    for x, neighbors in g.items():
        require(all(colors[x] != colors[y] for y in neighbors),
                "monochromatic edge at vertex {}".format(x))


def counts(g, colors, s):
    require(g.keys() == colors.keys(), "certificate vertex set")
    proper(g, colors)
    result = [sum(c == i for c in colors.values()) for i in range(1, 6)]
    require(result == [s] * 5, "unequal class sizes")
    return result


def certificate(g, colors, s):
    return {"counts": counts(g, colors, s),
            "colors": [colors[v] for v in sorted(g)]}


def components(g, vertices):
    """Oriented bipartitions of the induced components, including isolates."""
    unseen = set(vertices)
    result = []
    while unseen:
        start = min(unseen)
        unseen.remove(start)
        sides = [{start}, set()]
        stack = [(start, 0)]
        while stack:
            x, side = stack.pop()
            require(not (g[x] & sides[side]), "non-bipartite component")
            for y in g[x] & unseen:
                unseen.remove(y)
                sides[1 - side].add(y)
                stack.append((y, 1 - side))
        result.append(sides)
    return result


def balance(g, vertices):
    """Construct equal sides by dynamic programming over component flips."""
    vertices = set(vertices)
    if len(vertices) % 2:
        return None
    parts = components(g, vertices)
    target = len(vertices) // 2
    # At level i store how each reachable size was first made.
    parents = [{0: None}]
    for pair in parts:
        level = {}
        for size in parents[-1]:
            for choice, side in enumerate(pair):
                total = size + len(side)
                if total <= target:
                    level.setdefault(total, (size, choice))
        parents.append(level)
    if target not in parents[-1]:
        return None
    first = set()
    size = target
    for i in reversed(range(len(parts))):
        size, choice = parents[i + 1][size]
        first.update(parts[i][choice])
    return first, vertices - first


def triangle_patterns():
    palette = (1, 2, 3)
    blocked = []
    extensions = Counter()
    for forbidden in product((0,) + palette, repeat=3):
        valid = [p for p in permutations(palette)
                 if all(c != f for c, f in zip(p, forbidden))]
        extensions[len(valid)] += 1
        if not valid:
            blocked.append(forbidden)
        # In each all-present subcase the indicated exterior pair is adjacent.
        for i, j in [(1, 2), (0, 1), (0, 2)]:
            if forbidden[i] == 0 or forbidden[i] != forbidden[j]:
                require(valid, "replacement edge failed to protect the lift")
    require(blocked == [(c, c, c) for c in palette], "forbidden triples")
    return {"patterns": sum(extensions.values()), "blocked_before_reduction": blocked,
            "extension_count_histogram": dict(sorted(extensions.items()))}


def component_multisets(n):
    # Every connected graph in this class is one of the listed types.
    types = [(size, cycle) for size in range(1, n + 1)
             for cycle in ([False, True] if size >= 4 and size % 2 == 0 else [False])]

    def build(first, remaining, chosen):
        if remaining == 0:
            yield tuple(chosen)
        for i in range(first, len(types)):
            size, cycle = types[i]
            if size > remaining:
                break
            chosen.append((size, cycle))
            yield from build(i, remaining - size, chosen)
            chosen.pop()

    yield from build(0, n, [])


def component_graph(types):
    g = graph(sum(k for k, _ in types))
    start = 0
    for size, cycle in types:
        for x in range(start, start + size - 1):
            join(g, x, x + 1)
        if cycle:
            join(g, start, start + size - 1)
        start += size
    return g


def larger_side_vertices(g, remaining):
    """All vertices that can lie on the larger side of a near-balanced split.

    After removing two solo neighbors, the inserted center must go on the
    smaller side. Its possible remaining neighbor must lie on the larger side.
    Reachable side sizes of the other components are encoded by a bit set.
    """
    target = (len(remaining) + 1) // 2
    parts = components(g, remaining)
    result = set()
    for i, sides in enumerate(parts):
        sizes = 1
        for j, (left, right) in enumerate(parts):
            if i != j:
                sizes = (sizes << len(left)) | (sizes << len(right))
        for side in sides:
            missing = target - len(side)
            if missing >= 0 and sizes & (1 << missing):
                result.update(side)
    return result


def solo_graphs():
    orders = {}
    for n in range(3, 14, 2):
        stats = Counter(graphs=0, independent_triples=0, independent_pairs=0,
                        pairs_with_third_neighbor=0)
        for types in component_multisets(n):
            stats["graphs"] += 1
            g = component_graph(types)
            vertices = set(g)
            eligible = {x for x in g if len(g[x]) <= 1}
            possible = {}
            for x, y in combinations(range(n), 2):
                if x in g[y]:
                    continue
                stats["independent_pairs"] += 1
                pair = {x, y}
                larger = larger_side_vertices(g, vertices - pair)
                require(larger, "two solo neighbors with no third neighbor")
                require((eligible - pair) <= larger, "pendant insertion")
                stats["pairs_with_third_neighbor"] += len(eligible - pair)
                possible[x, y] = larger
            for x, y, z in combinations(range(n), 3):
                if y in g[x] or z in g[x] or z in g[y]:
                    continue
                stats["independent_triples"] += 1
                require(x in possible[y, z] or y in possible[x, z] or z in possible[x, y],
                        "three-solo exchange")
        orders[n] = dict(stats)
    totals = {key: sum(row[key] for row in orders.values()) for key in orders[3]}
    require((totals["graphs"], totals["independent_triples"]) == (328, 45936),
            "degree-two enumeration totals")
    return {"by_order": orders, "totals": totals}


def reaches_root(arcs, root, vertices):
    seen = {root}
    while True:
        new = {x for x, y in arcs if y in seen and x in vertices}
        if new <= seen:
            return seen == set(vertices)
        seen.update(new)


def trees_on_four(root):
    labels = set(range(4))
    others = sorted(labels - {root})
    for parents in product(*(sorted(labels - {x}) for x in others)):
        tree = frozenset(zip(others, parents))
        if reaches_root(tree, root, labels):
            yield tree


def leaves(tree):
    return {x for x, _ in tree} - {y for _, y in tree}


def digraphs():
    labels = set(range(4))
    root = 0
    positions = list(permutations(range(4), 2))
    trees = list(trees_on_four(root))
    reachable = need_reroot = paths = 0
    terminal_counts = Counter()
    total = 1 << len(positions)
    for mask in range(total):
        arcs = {arc for i, arc in enumerate(positions) if mask & (1 << i)}
        if not reaches_root(arcs, root, labels):
            continue
        reachable += 1
        terminals = [x for x in labels - {root}
                     if reaches_root({(a, b) for a, b in arcs if a != x and b != x},
                                     root, labels - {x})]
        terminal_counts[len(terminals)] += 1
        found = [tree for tree in trees if tree <= arcs]
        require(found, "missing spanning in-tree")
        if all(len(leaves(tree)) == 1 for tree in found):
            need_reroot += 1
        for tree in found:
            if len(leaves(tree)) != 1:
                continue
            paths += 1
            t = next(x for x, y in tree if y == root)
            # The last witness reverses its arc. Only the two preceding arcs
            # of this path are guaranteed to survive the changed classes.
            after = (tree - {(t, root)}) | {(root, t)}
            require(reaches_root(after, t, labels) and len(leaves(after)) == 2,
                    "rerooted path")
    require((total, reachable) == (4096, 2432), "fixed-root reachability count")
    return {"digraphs": total, "root_reachable": reachable, "need_reroot": need_reroot,
            "one_leaf_trees_rerooted": paths, "terminal_count_histogram": dict(terminal_counts)}


def basic_graphs():
    """Vertex-numbered drawings of KK12, Figures 1 and 2."""
    def diamond(a, b, c, d):
        # a and d are the two nonadjacent tips.
        return [(a, b), (a, c), (b, c), (b, d), (c, d)]

    def triangle(a, b, c):
        return [(a, b), (b, c), (c, a)]

    f1 = graph(10)
    for i in range(5):
        pair = (2 * i, 2 * i + 1)
        join(f1, *pair)
        for u in pair:
            for v in (2 * ((i + 1) % 5), 2 * ((i + 1) % 5) + 1):
                join(f1, u, v)
    ends = diamond(0, 1, 2, 3) + diamond(4, 5, 6, 7)
    middle = triangle(0, 1, 2) + triangle(3, 4, 5)
    middle += [(2, 3), (6, 0), (6, 4), (7, 1), (7, 5)]
    # F10 has a hexagon between two triangles, with alternating spokes.
    rings = triangle(0, 1, 2) + triangle(9, 10, 11)
    rings += [(3 + i, 3 + (i + 1) % 6) for i in range(6)]
    rings += [(0, 3), (1, 5), (2, 7), (9, 4), (10, 6), (11, 8)]
    return {
        "F1": (5, f1),
        "F5": (3, graph(6, diamond(0, 1, 2, 3) + [(0, 4), (4, 5), (5, 3)])),
        "F6": (3, graph(9, ends + [(0, 8), (8, 4), (3, 7)])),
        "F7": (3, graph(12, ends + diamond(8, 9, 10, 11) + [(0, 4), (3, 8), (7, 11)])),
        "F8": (3, graph(9, middle + [(6, 8), (8, 7)])),
        "F9": (3, graph(12, middle + diamond(8, 9, 10, 11) + [(6, 8), (7, 11)])),
        "F10": (3, graph(12, rings)),
    }


def proper_colorings(g, k):
    # Most constrained first, with a deterministic static vertex order.
    order = []
    while len(order) < len(g):
        seen = set(order)
        order.append(max(g.keys() - seen, key=lambda x: (len(g[x] & seen), len(g[x]), -x)))
    colors = {}

    def assign(i):
        if i == len(order):
            yield colors
            return
        v = order[i]
        forbidden = {colors[w] for w in g[v] if w in colors}
        for c in range(1, k + 1):
            if c not in forbidden:
                colors[v] = c
                yield from assign(i + 1)
                del colors[v]

    yield from assign(0)


def basic_checks():
    result = {}
    for name, (k, g) in basic_graphs().items():
        number = 0
        for colors in proper_colorings(g, k):
            sizes = Counter(colors.values())
            require(all(sizes[c] == len(g) // k for c in range(1, k + 1)),
                    "inequitable proper coloring of " + name)
            number += 1
        require(number > 0 and max(map(len, g.values())) <= k, "basic graph " + name)
        result[name] = {"order": len(g), "k": k, "proper_colorings": number,
                        "class_size": len(g) // k}
    g = graph(6, product(range(3), range(3, 6)))
    singletons = {}
    for colors in proper_colorings(g, 3):
        sizes = tuple(list(colors.values()).count(c) for c in (1, 2, 3))
        if sorted(sizes) == [1, 2, 3]:
            singleton = next(v for v in g if colors[v] == sizes.index(1) + 1)
            singletons.setdefault(sizes, set()).add(singleton)
    tests = 0
    for sizes in permutations((1, 2, 3)):
        for possible_neighbor in g:
            require(singletons[sizes] - {possible_neighbor}, "singleton meets external edge")
            tests += 1
        require(singletons[sizes] == set(g), "restricted singleton position")
    return {"basic_graphs": result, "K3_3": {"size_orders": 6, "edge_avoidance_tests": tests,
                                             "singleton_positions_per_order": 6}}


def consecutive_classes(s):
    classes = []
    offset = 0
    for size in (s - 1, s, s, s, s + 1):
        classes.append(set(range(offset, offset + size)))
        offset += size
    return classes


def witnesses(g, src, dest):
    return {v for v in src if not (g[v] & dest)}


def accessible(g, classes, root=0):
    arcs = {(x, y) for x, y in permutations(range(5), 2)
            if witnesses(g, classes[x], classes[y])}
    seen = {root}
    while True:
        more = {x for x, y in arcs if y in seen}
        if more <= seen:
            return seen
        seen.update(more)


def near_coloring(g, classes, s, expected_accessible):
    require(set(g) == set.union(*classes), "near-coloring vertex set")
    proper(g, class_map(classes))
    require(list(map(len, classes)) == [s - 1, s, s, s, s + 1], "initial class sizes")
    require(max(map(len, g.values())) <= 5, "maximum degree exceeded")
    require(accessible(g, classes) == set(range(expected_accessible)), "initial accessibility")


def incidence_example():
    s = 9
    classes = consecutive_classes(s)
    small, first, second, blue, green = classes
    g = graph(5 * s)
    edges = [(x, y) for x in range(4) for y in range(4, 9) if (x, y) != (0, 4)]
    large_side = sorted(blue | green)
    for i, (x, y) in enumerate(edges):
        v = large_side[i]
        join(g, v, i % 8)
        for copy in [sorted(first), sorted(second)]:
            join(g, v, copy[x])
            join(g, v, copy[y])
    near_coloring(g, classes, s, 3)
    swaps = 0
    for copy in [first, second]:
        for t in range(1, 4):
            for removed in combinations(sorted(copy), t):
                available = witnesses(g, large_side, copy - set(removed))
                require(len(available) < t, "bounded exchange unexpectedly succeeds")
                swaps += 1
    w = min(v for v in first if len(g[v]) == 5)
    shifted = [small | {w}, first - {w}, second, blue, green]
    require(accessible(g, shifted, root=1) == {0, 1, 2}, "root shift")
    y = min(v for v in large_side if w not in g[v])
    solo = g[y] & shifted[0]
    require(len(solo) == 1, "solo vertex after root shift")
    u = min(solo)
    sides = balance(g, set(large_side) - {y})
    final = [(shifted[0] - {u}) | {y}, shifted[1] | {u}, second, *sides]
    return dict(certificate(g, class_map(final), s), bounded_removals_checked=swaps,
                root_shift=w, solo_neighbor=y, exported_vertex=u)


Step = namedtuple("Step", "triangle exterior replacement before")


def reduce_triangles(g, core, reserve, domain, marked):
    core, domain = set(core), set(domain)
    current = induced(g, core | reserve | domain)
    history = []
    while True:
        selected = None
        for z in sorted(core - marked):
            if len(current[z] & domain) > 3:
                continue
            solos = sorted(y for y in current[z] & domain
                           if current[y] & core == {z} and len(current[y]) <= 3)
            selected = next(((z, l, r) for l, r in combinations(solos, 2)
                             if r in current[l]), None)
            if selected:
                break
        if selected is None:
            return current, core, domain, history
        z, l, r = selected
        removed = set(selected)
        external = [current[v] - removed for v in selected]
        require(all(len(neighbors) <= 1 for neighbors in external), "triangle exterior degree")
        exterior = tuple(next(iter(neighbors), None) for neighbors in external)
        zp, lp, rp = exterior
        replacement = None
        if None not in exterior:
            if lp in domain and rp in domain:
                replacement = (lp, rp)
            else:
                replacement = (lp if lp in reserve else rp, zp)
        after = induced(current, current.keys() - removed)
        if replacement is not None:
            join(after, *replacement)
        new_domain = domain - {l, r}
        require(all(len(after[x]) <= len(current[x]) for x in after), "degree growth")
        require(all(after[x] & new_domain <= current[x] & domain for x in core - {z}),
                "core neighborhood growth")
        require(all(len(after[x] & new_domain) <= 2 for x in new_domain), "domain degree")
        components(after, new_domain)
        history.append(Step(selected, exterior, replacement, current))
        current, core, domain = after, core - {z}, new_domain


def restore(current, history, colors):
    colors = dict(colors)
    proper(current, colors)
    for step in reversed(history):
        forbidden = [colors.get(v) for v in step.exterior]
        choice = next((perm for perm in permutations((1, 2, 3))
                       if all(c != f for c, f in zip(perm, forbidden))), None)
        require(choice is not None, "nested triangle has no lift")
        colors.update(zip(step.triangle, choice))
        # Includes protective edges created by earlier, still unreversed steps.
        proper(step.before, colors)
    return colors


def triangle_boundaries():
    """Exercise the actual reduction on paths, short cycles and coincident ends."""
    cases = [
        ("separate_path_pieces", (3, 4, 5), [], (4, 5)),
        ("four_cycle", (3, 4, 5), [(4, 5)], (4, 5)),
        ("six_cycle", (3, 4, 5), [(4, 8), (8, 9), (9, 5)], (4, 5)),
        ("one_reserve_end", (3, 6, 5), [], (6, 3)),
        ("two_reserve_ends", (3, 6, 7), [], (6, 3)),
        ("shared_reserve_end", (3, 6, 6), [], (6, 3)),
        ("shared_domain_end", (4, 4, 5), [], (4, 5)),
        ("missing_center_end", (None, 4, 5), [], None),
        ("missing_left_end", (3, None, 5), [], None),
        ("missing_right_end", (3, 4, None), [], None),
    ]
    reserve = {6, 7}
    domain = {1, 2, 3, 4, 5, 8, 9}
    verified = {}
    for name, exterior, extra, expected in cases:
        g = graph(11, [(0, 1), (1, 2), (2, 0), (10, 3)] + extra)
        for v, w in enumerate(exterior):
            if w is not None:
                join(g, v, w)
        current, core, d, steps = reduce_triangles(g, {0, 10}, reserve, domain, {10})
        require(len(steps) == 1 and steps[0].replacement == expected, name)
        require(core == {10} and d == domain - {1, 2}, name)
        if name in {"separate_path_pieces", "four_cycle", "six_cycle"}:
            connected = any(4 in left | right and 5 in left | right
                            for left, right in components(g, d))
            require(connected == (name != "separate_path_pieces"), name)
        # Independently choose palette membership for both reserve ends and
        # for a surviving, marked core vertex. No chosen color may be changed.
        trials = 0
        for flags in product((False, True), repeat=3):
            colors = {v: (4 if outside else 1)
                      for v, outside in zip((6, 7, 10), flags)}
            for left, right in components(current, d):
                colors.update(dict.fromkeys(left, 2))
                colors.update(dict.fromkeys(right, 3))
            lifted = restore(current, steps, colors)
            require(all(lifted[v] == c for v, c in colors.items()), name)
            require({lifted[v] for v in (0, 1, 2)} == {1, 2, 3}, name)
            proper(g, lifted)
            trials += 1
        verified[name] = trials
    return verified


def nested_example():
    s = 11
    small, first, other, _, _ = consecutive_classes(s)
    g = graph(5 * s)
    domain = list(range(3 * s - 1, 5 * s))
    domain_set = set(domain)
    blue, green = set(domain[1::2]), set(domain[::2])
    ordered_first = sorted(first)
    reserve_order = [min(small), *ordered_first[:2], *sorted(other)[:2]]
    reserve = set(reserve_order)
    core = sorted(first - reserve)
    outside = [small - reserve, other - reserve]
    for i, y in enumerate(domain):
        for original in outside:
            join(g, y, sorted(original)[i % len(original)])
        if i >= 7:
            join(g, y, core[3 + (i - 7) % 6])
    for i in range(3):
        z = core[i]
        left, right = domain[2 * i:2 * i + 2]
        for x, y in [(z, left), (z, right), (left, right),
                     (z, domain[2 * i + 2]), (right, domain[8 + 2 * i])]:
            join(g, x, y)
    # Make one surviving degree-four center for the second completion.
    join(g, core[3], domain[11])
    join(g, reserve_order[0], domain[0])
    for w in reserve_order:
        while len(g[w]) < 5:
            pool = [v for v in domain[6:] if len(g[v]) < 5 and v not in g[w]
                    and (w != reserve_order[0] or v != domain[6])]
            y = min(pool, key=lambda v: (len(g[v]), v))
            join(g, w, y)
    near_coloring(g, [small, first, other, blue, green], s, 3)
    heavy = {v for v in small | first | other if len(g[v] & domain_set) == 5}
    require(heavy == reserve, "starting reserve")
    require(all(all(g[y] & c for c in outside + [set(core)]) for y in domain),
            "initially missed core")
    marks = {v for v in core if len(g[v] & domain_set) == 4}
    current, c, d, history = reduce_triangles(g, set(core), reserve, domain_set, marks)
    require(len(history) == 3, "three nested reductions required")
    for i, step in enumerate(history):
        require(step.replacement == (reserve_order[0], domain[2 * i + 2]),
                "reserve edge in nested reduction")
        require(step.replacement[1] not in step.before[reserve_order[0]],
                "reserve edge must be new")
        if i:
            require(set(history[i - 1].replacement) & set(step.triangle)
                    and reserve_order[0] in step.exterior, "nested edge was not used")
    q = s - len(history)
    p = s - len(core)
    results = {}
    for case in (1, 2, 3):
        exported = set()
        returned = set()
        z = None
        if case == 1:
            y = min(v for v in d if not current[v] & c)
            returned.add(y)
        elif case == 2:
            y = min(v for v in d if len(current[v] & c) == 1 and current[v] & marks)
            exported = current[y] & marks
            returned.add(y)
        else:
            for center in sorted(c - marks):
                solos = sorted(v for v in d & current[center] if current[v] & c == {center})
                for u, v in combinations(solos, 2):
                    if v not in current[u] and balance(current, (d - {u, v}) | {center}):
                        z, returned = center, {u, v}
                        break
                if returned:
                    break
            require(z is not None, "two-solo completion absent")
        forbidden = set.union(*(current[y] & reserve for y in returned))
        need = p if exported else p - 1
        choices = list(combinations(sorted(reserve - forbidden), need))
        require(choices, "no eligible reserve allocation")
        for reserve_choice in choices:
            take = set(reserve_choice)
            local = (c - exported) | returned | take
            pair_vertices = d - returned
            if z is not None:
                local.remove(z)
                pair_vertices.add(z)
            sides = balance(current, pair_vertices)
            require(sides is not None and all(len(a) == q for a in [local, *sides]),
                    "local completion sizes")
            outside_first = outside[0] | exported
            require(all(not (g[x] & outside[0]) for x in exported), "outside target")
            remaining = sorted(reserve - take)
            first_share = s - len(outside_first)
            classes = [local, *sides, outside_first | set(remaining[:first_share]),
                       outside[1] | set(remaining[first_share:])]
            colors = restore(current, history, class_map(classes))
            checked = certificate(g, colors, s)
            if case not in results:
                results[case] = dict(checked, allocations_checked=len(choices),
                                     restored_triangles=len(history),
                                     outside_center=sorted(exported))
    return {"s": s, "reserve": reserve_order,
            "steps": [{"triangle": h.triangle, "exterior": h.exterior,
                       "new_edge": h.replacement} for h in history],
            "completions": results}


def plant_multicore(kind, direction):
    """Plant four accessible-to-large bipartite pairs on the same large class.

    The opposite cyclic choices of helper leaf realize a Hall certificate for
    every prescribed target. All vertex degrees are checked on the whole graph.
    """
    s = {"K4": 23, "theta": 24}[kind]
    classes = consecutive_classes(s)
    large = sorted(classes[4])
    g = graph(5 * s)
    candidates = {}
    partner = {}
    for i in range(4):
        x = sorted(classes[i])
        block = large[6 * i:6 * i + 6]
        if kind == "K4":
            # Subdivide K4, assigning its six edges to this block of L.
            edges = list(combinations(range(4), 2))
            used = 4 if i == 0 else 5  # extra singleton in a full class
        elif i == 0:
            # Two theta components with three length-two paths apiece.
            edges = [(0, 1)] * 3 + [(2, 3)] * 3
            used = 4
        else:
            # Subdivide K2,3, a theta with three paths between its poles.
            edges = list(product(range(2), range(2, 5)))
            used = 5
        for y, (a, b) in zip(block, edges):
            join(g, x[a], y)
            join(g, x[b], y)
        remaining = [y for y in large if y not in block]
        require(len(x[used:]) == len(remaining), "unmatched path endpoints")
        partner[i] = dict(zip(remaining, x[used:]))
        for y, v in partner[i].items():
            join(g, y, v)
        candidates[i] = x[:used]
    if direction is None:
        plant_single_terminal(g, classes)
    else:
        for source in range(1, 4):
            helper = 1 + (source - 1 + direction) % 3
            for y in large[6 * source:6 * source + 6]:
                x = partner[helper][y]
                targets = sorted(candidates[source], key=lambda v: (len(g[v]), v))[:2]
                for v in targets:
                    join(g, x, v)
    near_coloring(g, classes, s, 4)
    return g, classes, s


def ordered_components(g, first, large):
    pair = first | large
    for left, right in components(g, pair):
        vertices = left | right
        yield vertices, vertices & first, vertices & large


def special(g, first, large):
    for vertices, x, y in ordered_components(g, first, large):
        if len(vertices) == 1 and x:
            continue
        if y and all(len(g[v] & x) == 2 for v in y):
            continue
        degrees = [len(g[v] & vertices) for v in vertices]
        if len(vertices) % 2 == 0 and max(degrees) <= 2 and degrees.count(1) == 2:
            continue
        return False
    return True


def two_core(g, vertices):
    remaining = set(vertices)
    while True:
        remove = {v for v in remaining if len(g[v] & remaining) < 2}
        if not remove:
            return remaining
        remaining -= remove


def hall_certificate(g, classes, source, helper):
    x, p, large = classes[source], classes[helper], classes[4]
    paths = []
    for vertices, _, _ in ordered_components(g, p, large):
        ends = [v for v in vertices if len(g[v] & vertices) == 1]
        if (len(vertices) % 2 or len(ends) != 2
                or any(len(g[v] & vertices) > 2 for v in vertices)):
            continue
        if all(len(g[v] & x) == 2 for v in ends):
            paths.append(tuple(sorted(ends)))
    for size in range(1, len(paths) + 1):
        for family in combinations(paths, size):
            endpoints = {v for path in family for v in path}
            u = set.union(*(g[v] & x for v in endpoints))
            if len(u) >= size:
                continue
            h = sorted(v for v in u if len(g[v] & endpoints) == 5)
            require(len(endpoints) == 2 * size and sum(len(g[v] & u) for v in endpoints)
                    == 4 * size, "Hall incidence count")
            require(len(h) >= 4 * (size - len(u)), "Hall witness count")
            require(all(g[v] <= endpoints <= p | large for v in h), "Hall neighborhoods")
            return {"source": source, "helper_leaf": helper, "path_endpoints": family,
                    "union": sorted(u), "saturated_vertices": h}
    raise ValueError("planted paths have no Hall deficiency")


def check_heavy(g, classes):
    large = classes[4]
    by_class = []
    for x in classes[:4]:
        neigh = set()
        for v in x:
            large_neighbors = g[v] & large
            if len(large_neighbors) >= 3:
                require(all(len(g[y] & x) == 2 for y in large_neighbors),
                        "heavy vertex has a solo neighbor")
                neigh.update(large_neighbors)
        require(neigh, "accessible class has no heavy vertex")
        by_class.append(neigh)
    for a, b in combinations(by_class, 2):
        require(a.isdisjoint(b), "heavy vertices share a large-class neighbor")


def finish_from_leaf(g, classes, leaves_to_try=(1, 2, 3)):
    """Export one vertex along a path avoiding its leaf and balance the pair."""
    for i in leaves_to_try:
        allowed = set(range(4)) - {i}
        for u in sorted(classes[i]):
            for target in sorted(allowed):
                if g[u] & classes[target]:
                    continue
                path = class_path(g, classes, target, 0, allowed)
                if path is None:
                    continue
                sides = balance(g, (classes[i] - {u}) | classes[4])
                if sides is None:
                    break
                result = shift_path(g, classes, path)
                result[target].add(u)
                result[i], result[4] = sides
                return class_map(result)
    return None


def rotate_examples(g, classes, s):
    large = classes[4]
    old_cores = [two_core(g, x | large) for x in classes[:4]]
    chosen = [min(v for v in classes[i] if len(g[v] & old_cores[i]) >= 3)
              for i in range(4)]
    statistics = Counter()
    samples = {}
    for length in (2, 3, 4):
        for cycle in permutations(range(4), length):
            if cycle[0] != min(cycle):
                continue
            moves = list(zip(cycle, cycle[1:] + cycle[:1]))
            if any(g[chosen[i]] & classes[j] for i, j in moves):
                continue
            new = [set(x) for x in classes]
            for i, j in moves:
                new[i].remove(chosen[i])
                new[j].add(chosen[i])
            require(list(map(len, new)) == list(map(len, classes)), "rotation sizes")
            proper(g, class_map(new))
            for i in (1, 2, 3):
                before = witnesses(g, classes[i], classes[0])
                survivors = before & witnesses(g, new[i], new[0])
                require(len(before) >= 4 and len(survivors) >= len(before) - 3,
                        "an arc of the rotated star was lost")
            require(accessible(g, new) == {0, 1, 2, 3}, "rotated accessibility")
            for prev, i in moves:
                if i == 0:
                    continue
                lost = g[chosen[i]] & old_cores[i]
                incoming = g[chosen[prev]] & large
                require(len(lost) >= 3 and len(incoming) >= 3 and lost.isdisjoint(incoming),
                        "old core and incoming large-class neighborhood")
                require(not special(g, new[i], large),
                        "rotated pair retained specialness despite failed inclusion")
            col = finish_from_leaf(g, new)
            require(col is not None, 'rotated example could not be completed')
            record = certificate(g, col, s)
            statistics[length] += 1
            if length not in samples:
                samples[length] = dict(record, cycle=cycle, moved=[chosen[i] for i in cycle])
    require(set(statistics) == {2, 3, 4}, "rotation length coverage")
    return {"cycles_checked": dict(statistics), "coloring_by_cycle_length": samples}


def multicore_checks(kind):
    results = []
    coverage = {}
    for direction in (1, -1):
        g, classes, s = plant_multicore(kind, direction)
        for x in classes[:4]:
            require(special(g, x, classes[4]), "initial ordered pair is not special")
        check_heavy(g, classes)
        actual = {}
        hall = []
        for source in range(1, 4):
            helper = 1 + (source - 1 + direction) % 3
            cert = hall_certificate(g, classes, source, helper)
            hall.append(cert)
            for y in range(4):
                if y == source:
                    continue
                key = "{}->{}".format(source, y)
                candidates = witnesses(g, classes[source], classes[y])
                actual[key] = len(candidates)
                require(len(candidates) >= 4, "fewer than four witnesses into target")
                if y != helper:
                    saturated = set(cert["saturated_vertices"])
                    require(saturated <= candidates, "Hall vertices meet prescribed target")
                    coverage[key] = len(saturated)
        result = {"helper_direction": direction, "witness_counts": actual,
                  "hall_certificates": hall, "heavy_neighborhoods_disjoint": True}
        result.update(rotate_examples(g, classes, s))
        results.append(result)
    require(len(coverage) == 9 and min(coverage.values()) >= 4, "ordered Hall coverage")
    return {"s": s, "single_terminal": single_terminal_example(kind),
            "hall_witnesses_by_prescribed_target": coverage, "instances": results}


def plant_single_terminal(g, classes):
    """Make the only interclass arcs on A the directed four-cycle."""
    large = classes[4]
    required = {}
    slack = {}
    for i, x in enumerate(classes[:4]):
        for v in x:
            targets = set(range(4)) - {i}
            if len(g[v] & large) >= 2:
                targets.remove((i - 1) % 4)
            required[v] = targets
            slack[v] = 5 - len(g[v]) - len(targets)
    for i, j in combinations(range(4), 2):
        left = sorted(v for v in classes[i] if j in required[v])
        right = sorted(v for v in classes[j] if i in required[v])
        if len(left) > len(right):
            left, right = right, left
        for v, w in zip(left, right):
            join(g, v, w)
        for w in right[len(left):]:
            v = max(left, key=lambda u: (slack[u], -u))
            require(slack[v] > 0, "single-terminal degree budget")
            join(g, v, w)
            slack[v] -= 1


def class_path(g, classes, start, target, allowed):
    paths = [[start]]
    seen = {start}
    for path in paths:
        x = path[-1]
        if x == target:
            return path
        for j in sorted(allowed - seen):
            if witnesses(g, classes[x], classes[j]):
                seen.add(j)
                paths.append(path + [j])
    return None


def shift_path(g, classes, path):
    new = [set(x) for x in classes]
    for i, j in zip(path, path[1:]):
        witness = min(witnesses(g, classes[i], classes[j]))
        new[i].remove(witness)
        new[j].add(witness)
    return new


def matching(sets):
    """Assign distinct representatives by augmenting paths."""
    owners = {}

    def augment(i, seen):
        for v in sorted(sets[i] - seen):
            seen.add(v)
            if v not in owners or augment(owners[v], seen):
                owners[v] = i
                return True
        return False

    for i in range(len(sets)):
        if not augment(i, set()):
            return None
    return {i: v for v, i in owners.items()}


def switched_leaf(g, classes, leaf, target):
    """Implement the representative-system alternative in Lemma 3.2."""
    x, large, z = classes[leaf], classes[4], classes[target]
    forced, flexible = [], []
    for vertices, _, _ in ordered_components(g, x, large):
        ends = [v for v in vertices if len(g[v] & vertices) == 1]
        if len(ends) != 2 or len(vertices) % 2 or max(len(g[v] & vertices) for v in vertices) > 2:
            continue
        p = next(v for v in ends if v in x)
        ell = next(v for v in ends if v in large)
        if len(g[ell] & z) == 1:
            continue
        if len(g[p] & z) == 1:
            forced.append(vertices)
        else:
            require(len(g[p] & z) == len(g[ell] & z) == 2, "path-end degree")
            flexible.append((p, ell, vertices))
    reps = matching([(g[p] | g[ell]) & z for p, ell, _ in flexible])
    if reps is None:
        return None
    for i, (_, ell, path) in enumerate(flexible):
        if reps[i] not in g[ell]:
            forced.append(path)
    switched = [set(a) for a in classes]
    for path in forced:
        switched[leaf] ^= path
        switched[4] ^= path
    proper(g, class_map(switched))
    return switched, len(forced)


def single_terminal_example(kind):
    g, classes, s = plant_multicore(kind, None)
    arcs = {(i, j) for i, j in permutations(range(4), 2)
            if witnesses(g, classes[i], classes[j])}
    require(arcs == {(0, 3), (1, 0), (2, 1), (3, 2)}, "single-leaf access tree")
    movable = witnesses(g, classes[3], classes[2])
    for u in movable:
        require(balance(g, (classes[3] - {u}) | classes[4]) is None,
                "initial leaf already has a two-color repair")
    t = min(witnesses(g, classes[1], classes[0]))
    # Relabel the new small class as 0 and the old small class as 1.
    rerooted = [classes[1] - {t}, classes[0] | {t}, *classes[2:]]
    tree = [(1, 0), (2, 0), (3, 2)]
    require(all(witnesses(g, rerooted[i], rerooted[j]) for i, j in tree),
            "two-leaf tree after the root shift")
    proper(g, class_map(rerooted))
    moves = 0
    route = "export after root shift"
    coloring = finish_from_leaf(g, rerooted, (1, 3))
    if coloring is None:
        for leaf, target in ((1, 3), (3, 1)):
            choice = switched_leaf(g, rerooted, leaf, target)
            if choice is None:
                continue
            switched, moves = choice
            require(all(witnesses(g, switched[i], switched[j]) for i, j in tree),
                    "path switches lost the spanning tree")
            route = "whole-path switches and export"
            path = class_path(g, switched, 4, 0, set(range(5)))
            if path is not None:
                coloring = class_map(shift_path(g, switched, path))
                route = "whole-path switches and access from the large class"
            else:
                require(not special(g, switched[target], switched[4]),
                        "representative system did not break specialness")
                coloring = finish_from_leaf(g, switched, (target,))
            if coloring is not None:
                break
    require(coloring is not None, "single-terminal example not completed")
    return dict(certificate(g, coloring, s), initially_movable_in_leaf=len(movable),
                initial_two_color_repairs=0, rerooting_witness=t, switched_paths=moves,
                completion=route)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("verification_summary.json"),
                        help="destination for the deterministic JSON summary")
    args = parser.parse_args()
    result = {
        "triangle_lifting": triangle_patterns(),
        "triangle_boundary_lifts": triangle_boundaries(),
        "two_solo_neighbors": solo_graphs(),
        "four_class_digraphs": digraphs(),
        "published_finite_graphs": basic_checks(),
        "constructive_examples": {
            "incidence_graph": incidence_example(),
            "nested_reductions": nested_example(),
            "K4_multicore": multicore_checks("K4"),
            "theta_multicore": multicore_checks("theta"),
        },
        "status": "passed",
    }
    # A failed check leaves the previous summary intact.
    payload = json.dumps(result, sort_keys=True, indent=2) + "\n"
    temporary = None
    try:
        with NamedTemporaryFile("w", encoding="utf-8", dir=args.output.parent,
                                prefix="." + args.output.name + ".", delete=False) as out:
            temporary = Path(out.name)
            out.write(payload)
        os.replace(temporary, args.output)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()
    print("All finite checks passed. Wrote {}.".format(args.output))


if __name__ == "__main__":
    main()
