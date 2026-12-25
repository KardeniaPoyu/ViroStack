"""Louvain communities (Blondel et al. 2008 J. Stat. Mech. P10008) of a graph without weights, in whole numbers.

networkx 3.5 compares the gains of moving a node in floating point. Where a move changes nothing, rounding can
make 1e-17 of it, and the same nodes are then moved round for ever: once in some thousand small networks, which a
permutation test goes through in one run. With exact gains every move improves the modularity, so it must end.
"""

import numpy as np


def louvain(graph, seed):
    """The communities, a list of sets of nodes. The nodes are visited in an order drawn with ``seed``."""
    rng = np.random.default_rng(seed)
    parts = [{node} for node in graph]
    place = {node: i for i, node in enumerate(graph)}
    # Links between parts; those inside a part count from both ends, so that a row adds up to its degrees.
    links = [{place[other]: 1 for other in graph[node]} for node in graph]
    while True:
        home = one_level(links, rng)
        names = {old: new for new, old in enumerate(dict.fromkeys(home))}
        if len(names) == len(parts):
            return parts
        merged = [set() for _ in names]
        joined = [{} for _ in names]
        for i, row in enumerate(links):
            here = names[home[i]]
            merged[here] |= parts[i]
            for j, count in row.items():
                there = names[home[j]]
                joined[here][there] = joined[here].get(there, 0) + count
        parts, links = merged, joined


def one_level(links, rng):
    """The community of every part once no single move improves the modularity."""
    degree = [sum(row.values()) for row in links]
    whole, home, inside = sum(degree), list(range(len(links))), list(degree)
    order, moved = rng.permutation(len(links)).tolist(), True
    while moved:
        moved = False
        for i in order:
            old, near = home[i], {}
            for j, count in links[i].items():
                if j != i:
                    near[home[j]] = near.get(home[j], 0) + count
            inside[old] -= degree[i]

            def worth(k):
                return whole * near.get(k, 0) - degree[i] * inside[k]

            best, most = old, worth(old)
            for k in near:
                if worth(k) > most:
                    best, most = k, worth(k)
            inside[best] += degree[i]
            if best != old:
                home[i], moved = best, True
    return home
