#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Exact minimum vertex cover for batches of small undirected graphs.

Entry for the make.fun bounty "Minimum Vertex Cover: Fast Exact Graph
Kernel" (u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).
Reads one batch file from $MAKEFUN_INPUT_DIR (default /input) and writes
one answer per graph to $MAKEFUN_OUTPUT_DIR (default /output).

Method (least CPU wins, so the solver is a hybrid chosen per component):

* The graph is split into connected components; isolated vertices are
  never in a cover.
* Trees are solved by a two-state DP, cycles directly, and sparse
  bipartite components by Koenig's theorem (maximum matching).
* Leaf batch reduction: every leaf can be taken into a maximum
  independent set together with all other leaves (except disjoint
  edges, handled separately), so leaves and their neighbours are
  removed in bulk and the remainder is re-split.
* Everything else is solved as a maximum independent set, i.e. a
  maximum clique in the complement graph, by a Tomita-style
  branch-and-bound over Python-int bitmasks.  A greedy colouring of
  the complement (colour classes are cliques of the original graph)
  bounds every branch; the colour sort picks the highest set bit
  first and stores only colour-class end positions, which measured
  fastest in pure Python.  A degree-ordered greedy independent set
  seeds the incumbent.

Standard library only, no network.
"""

import os

BIT = tuple(1 << i for i in range(64))


def solve_one(n, adj):
    """Size of a minimum vertex cover of the graph (n, adj bitmasks)."""
    if n <= 1:
        return 0
    degs = list(map(int.bit_count, adj))
    m = sum(degs) // 2
    if m == 0:
        return 0
    if m == n * (n - 1) // 2:
        return n - 1
    active = 0
    for a in adj:
        active |= a
    # Connected components, tracking a bipartition when the graph is
    # sparse enough that a matching could beat the clique search.
    track_bip = m <= 3 * n
    comps = []
    rem = active
    while rem:
        lsb = rem & -rem
        comp = lsb
        part0 = lsb
        part1 = 0
        frontier = lsb
        parity = 0
        bip = True
        while frontier:
            nb = 0
            f = frontier
            if track_bip:
                same = part0 if parity == 0 else part1
                while f:
                    b = f & -f
                    v = b.bit_length() - 1
                    f ^= b
                    av = adj[v]
                    if av & same:
                        bip = False
                    nb |= av
            else:
                while f:
                    b = f & -f
                    v = b.bit_length() - 1
                    f ^= b
                    nb |= adj[v]
            frontier = nb & rem & ~comp
            parity ^= 1
            if parity:
                part1 |= frontier
            else:
                part0 |= frontier
            comp |= frontier
            if comp == rem and not track_bip:
                break
        rem &= ~comp
        comps.append((comp, part0, part1, bip and track_bip))
    if len(comps) == 1:
        comp, part0, part1, bip = comps[0]
        return cover_component(n, adj, degs, m, comp, part0, part1, bip,
                               leaf_count=degs.count(1))
    total = 0
    for comp, part0, part1, bip in comps:
        deg_sum = 0
        x = comp
        while x:
            b = x & -x
            v = b.bit_length() - 1
            x ^= b
            deg_sum += degs[v]
        total += cover_component(n, adj, degs, deg_sum // 2, comp,
                                 part0, part1, bip)
    return total


def cover_component(n, adj, degs, m, comp, part0, part1, bip,
                    leaf_count=None):
    """Minimum vertex cover of one connected component (mask comp).

    degs[v] is the degree of v inside the component's ambient graph;
    m is the component's edge count.
    """
    k = comp.bit_count()
    if k <= 2:
        return k - 1 if k == 2 else 0
    if m == k - 1:
        return tree_cover(adj, comp)
    if bip and m <= 3 * k:
        return matching_cover(adj, part0, part1)
    if leaf_count is None:
        leaf_count = 0
        x = comp
        while x:
            b = x & -x
            v = b.bit_length() - 1
            x ^= b
            if degs[v] == 1:
                leaf_count += 1
    # Leaf reduction pays when leaves are many or the graph is sparse;
    # with one or two leaves in a denser graph the clique search on the
    # whole component is faster than reducing and re-splitting.
    if leaf_count and (leaf_count >= 3 or m <= 2 * k):
        return k - alpha_reduced(n, adj, comp)
    if m == k and leaf_count == 0:
        return (k + 1) // 2  # a simple cycle
    return k - mcq_alpha(n, adj, degs, comp)


def alpha_reduced(n, adj, mask):
    """Maximum independent set size of the subgraph induced by mask,
    after bulk leaf reduction; the remainder is split and solved
    component by component."""
    add = 0
    m = mask
    while True:
        leaves = 0
        neigh = 0
        x = m
        while x:
            b = x & -x
            v = b.bit_length() - 1
            x ^= b
            nb = adj[v] & m
            if nb == 0:
                add += 1
                m ^= b
            elif nb & (nb - 1) == 0:
                leaves |= b
                neigh |= nb
        if not leaves:
            break
        # Leaves whose neighbour is also a leaf form disjoint edges:
        # each contributes one, not two.
        paired = 0
        x = leaves
        while x:
            b = x & -x
            v = b.bit_length() - 1
            x ^= b
            if adj[v] & leaves:
                paired |= b
        if paired:
            add += paired.bit_count() // 2
            m &= ~paired
            leaves &= ~paired
            neigh = 0
            x = leaves
            while x:
                b = x & -x
                v = b.bit_length() - 1
                x ^= b
                neigh |= adj[v] & m
        if leaves:
            add += leaves.bit_count()
            m &= ~(leaves | neigh)
        if not m:
            return add
    if not m:
        return add
    degs = [(adj[v] & m).bit_count() if (m >> v) & 1 else 0
            for v in range(n)]
    total = add
    rem = m
    while rem:
        lsb = rem & -rem
        comp = lsb
        part0 = lsb
        part1 = 0
        frontier = lsb
        parity = 0
        bip = True
        while frontier:
            nb = 0
            f = frontier
            same = part0 if parity == 0 else part1
            while f:
                b = f & -f
                v = b.bit_length() - 1
                f ^= b
                av = adj[v]
                if av & same:
                    bip = False
                nb |= av
            frontier = nb & rem & ~comp
            parity ^= 1
            if parity:
                part1 |= frontier
            else:
                part0 |= frontier
            comp |= frontier
        rem &= ~comp
        k = comp.bit_count()
        deg_sum = 0
        x = comp
        while x:
            b = x & -x
            v = b.bit_length() - 1
            x ^= b
            deg_sum += degs[v]
        total += k - cover_component(n, adj, degs, deg_sum // 2, comp,
                                     part0, part1, bip)
    return total


def tree_cover(adj, comp):
    """Minimum vertex cover of a tree by DP from the leaves up."""
    n = len(adj)
    root = (comp & -comp).bit_length() - 1
    parent = [-2] * n
    parent[root] = -1
    order = [root]
    for v in order:
        x = adj[v] & comp
        while x:
            b = x & -x
            u = b.bit_length() - 1
            x ^= b
            if parent[u] == -2:
                parent[u] = v
                order.append(u)
    dp_in = [0] * n
    dp_out = [0] * n
    for v in reversed(order):
        si = 1
        so = 0
        x = adj[v] & comp
        while x:
            b = x & -x
            u = b.bit_length() - 1
            x ^= b
            if parent[u] == v:
                iu = dp_in[u]
                ou = dp_out[u]
                si += iu if iu < ou else ou
                so += iu
        dp_in[v] = si
        dp_out[v] = so
    a = dp_in[root]
    b = dp_out[root]
    return a if a < b else b


def matching_cover(adj, part0, part1):
    """Minimum vertex cover of a bipartite graph = maximum matching
    (Koenig).  Greedy matching first, then augmenting paths."""
    if part0.bit_count() <= part1.bit_count():
        left_mask, right_mask = part0, part1
    else:
        left_mask, right_mask = part1, part0
    left = []
    x = left_mask
    while x:
        b = x & -x
        v = b.bit_length() - 1
        x ^= b
        left.append(((adj[v] & right_mask).bit_count(), v))
    left.sort()
    n = len(adj)
    match_r = [-1] * n
    matched = [False] * n
    size = 0
    for _, u in left:
        x = adj[u] & right_mask
        while x:
            b = x & -x
            v = b.bit_length() - 1
            x ^= b
            if match_r[v] < 0:
                match_r[v] = u
                matched[u] = True
                size += 1
                break
    if size == len(left):
        return size

    def augment(u, seen):
        x = adj[u] & right_mask & ~seen[0]
        while x:
            b = x & -x
            v = b.bit_length() - 1
            x ^= b
            seen[0] |= b
            w = match_r[v]
            if w < 0 or augment(w, seen):
                match_r[v] = u
                return True
        return False

    for _, u in left:
        if not matched[u] and augment(u, [0]):
            matched[u] = True
            size += 1
            if size == len(left):
                break
    return size


def mcq_alpha(n, adj, degs, comp):
    """Maximum independent set size inside comp, as a maximum clique
    in the complement graph (Tomita-style branch and bound).

    Colour classes of the complement are cliques of the original
    graph, so greedily colouring the complement bounds the clique
    size.  Note avail &= adj[v] is exactly "keep the vertices that
    may share v's colour": original neighbours of v, excluding v
    itself and its complement neighbours.
    """
    full = (1 << n) - 1
    cadj = [full ^ a ^ b for a, b in zip(adj, BIT)]
    # Greedy independent set, lowest degree first, seeds the incumbent.
    order0 = sorted(range(n), key=degs.__getitem__)
    blocked = 0
    best = 0
    for v in order0:
        b = BIT[v]
        if comp & b and not blocked & b:
            best += 1
            blocked |= b | adj[v]

    def color_sort(p, adj=adj, BIT=BIT):
        order = []
        ends = []
        oa = order.append
        while p:
            avail = p
            while avail:
                v = avail.bit_length() - 1
                oa(v)
                p ^= BIT[v]
                avail &= adj[v]
            ends.append(len(order))
        return order, ends

    def expand(depth, order, ends, p, cadj=cadj, BIT=BIT):
        nonlocal best
        limit = best - depth
        color = len(ends)
        boundary = ends[-2] if color > 1 else 0
        for i in range(len(order) - 1, -1, -1):
            while i < boundary:
                color -= 1
                boundary = ends[color - 2] if color > 1 else 0
            if color <= limit:
                return
            v = order[i]
            np_ = p & cadj[v]
            if np_:
                if np_.bit_count() >= limit:
                    o, e = color_sort(np_)
                    if len(e) >= limit:
                        expand(depth + 1, o, e, np_)
                        limit = best - depth
            elif limit < 1:
                best = depth + 1
                limit = 1
            p ^= BIT[v]

    o, e = color_sort(comp)
    if len(e) > best:
        expand(0, o, e, comp)
    return best


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    answers = []
    if nums:
        idx = 1
        bit = BIT
        for _ in range(nums[0]):
            n = nums[idx]
            m = nums[idx + 1]
            idx += 2
            adj = [0] * n
            seg = nums[idx:idx + 2 * m]
            idx += 2 * m
            it = iter(seg)
            for u, v in zip(it, it):
                adj[u] |= bit[v]
                adj[v] |= bit[u]
            answers.append(str(solve_one(n, adj)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers))
        if answers:
            fh.write("\n")


if __name__ == "__main__":
    main()
