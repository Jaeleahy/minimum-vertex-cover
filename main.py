#!/usr/bin/env python3
"""Exact minimum vertex cover for batches of small undirected graphs.

Input format: first integer T, then T graphs. Each graph starts with
"N M" followed by M lines "u v" (0 <= u, v < N). For every graph the
size of a minimum vertex cover is printed on its own line.

Method, per graph:
  * split into connected components (covers add up over components);
  * a bipartite component is solved exactly by Koenig's theorem
    (minimum cover = maximum matching, found with augmenting paths);
  * any other component (N <= 40 overall) is solved as a maximum
    independent set, i.e. a maximum clique in the complement graph,
    with a Tomita-style branch and bound using greedy colouring bounds
    and bitmask adjacency.

In the grading sandbox the program reads /input/<id>.in and writes
/output/<id>.out; locally it reads stdin and writes stdout.
"""

import os
import sys

sys.setrecursionlimit(10000)


def max_clique_size(adj, n):
    """Size of a maximum clique; adj[i] is a bitmask of i's neighbours."""
    if n == 0:
        return 0

    # Greedy clique as an initial lower bound, trying a few starts.
    best = 1
    order = sorted(range(n), key=lambda v: -bin(adj[v]).count("1"))
    for start in order[: min(n, 8)]:
        size = 1
        cand = adj[start]
        while cand:
            # pick the candidate with most neighbours inside cand
            pick, pick_deg = -1, -1
            m = cand
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                deg = bin(adj[v] & cand).count("1")
                if deg > pick_deg:
                    pick, pick_deg = v, deg
                m ^= lsb
            size += 1
            cand &= adj[pick]
        if size > best:
            best = size
    if best == n:
        return n

    def colour_sort(p):
        """Greedy colouring of candidate list p.

        Returns (vertices, colours) with colours non-decreasing, so
        colours[i] bounds any clique inside vertices[:i + 1].
        """
        verts = []
        cols = []
        uncoloured = list(p)
        colour = 0
        while uncoloured:
            colour += 1
            this_class = []
            rest = []
            for v in uncoloured:
                if all(not (adj[v] >> u) & 1 for u in this_class):
                    this_class.append(v)
                    verts.append(v)
                    cols.append(colour)
                else:
                    rest.append(v)
            uncoloured = rest
        return verts, cols

    def expand(depth, p, cols):
        nonlocal best
        for i in range(len(p) - 1, -1, -1):
            if depth + cols[i] <= best:
                return
            v = p[i]
            new_p = [u for u in p[:i] if (adj[v] >> u) & 1]
            if new_p:
                new_p, new_cols = colour_sort(new_p)
                expand(depth + 1, new_p, new_cols)
            elif depth + 1 > best:
                best = depth + 1

    verts, cols = colour_sort(order)
    expand(0, verts, cols)
    return best


def bipartite_cover(nodes, adj, colour):
    """Minimum cover of a bipartite component via maximum matching."""
    left = [v for v in nodes if colour[v] == 0]
    match_r = {}  # right vertex -> left vertex

    def augment(u, seen):
        m = adj[u]
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if v in seen:
                continue
            seen.add(v)
            if v not in match_r or augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    matching = 0
    # Most-constrained left vertices first keeps augmenting paths short.
    for u in sorted(left, key=lambda x: bin(adj[x]).count("1")):
        if augment(u, set()):
            matching += 1
    return matching


def sparse_cover(nodes, adj):
    """Exact cover by branch-and-reduce; strong on low-degree graphs.

    Reductions: isolated vertices drop out, and for a leaf the leaf's
    neighbour belongs to some minimum cover. Branching picks a vertex
    of maximum degree v: either v is in the cover, or all of N(v) is.
    A maximal matching bounds the cover from below for pruning.
    """
    index = {v: i for i, v in enumerate(nodes)}
    n = len(nodes)
    local = [0] * n
    for v in nodes:
        mask = 0
        m = adj[v]
        while m:
            lsb = m & -m
            mask |= 1 << index[lsb.bit_length() - 1]
            m ^= lsb
        local[index[v]] = mask

    # Greedy cover as the initial incumbent.
    active = (1 << n) - 1
    best = 0
    while True:
        pick, pick_deg = -1, 0
        m = active
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            deg = bin(local[v] & active).count("1")
            if deg > pick_deg:
                pick, pick_deg = v, deg
            m ^= lsb
        if pick_deg == 0:
            break
        best += 1
        active &= ~(1 << pick)

    def search(active, taken):
        nonlocal best
        # Reductions, repeated until none applies.
        while True:
            changed = False
            m = active
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                if not (active >> v) & 1:
                    continue
                nbrs = local[v] & active
                deg = bin(nbrs).count("1")
                if deg == 0:
                    active &= ~(1 << v)
                    changed = True
                elif deg == 1:
                    u = (nbrs & -nbrs).bit_length() - 1
                    taken += 1
                    active &= ~(1 << u)
                    changed = True
            if not changed:
                break
        if taken >= best:
            return
        # Maximal-matching lower bound; also finds the branch vertex.
        matched = 0
        bound = 0
        pick, pick_deg = -1, 0
        m = active
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            deg = bin(local[v] & active).count("1")
            if deg > pick_deg:
                pick, pick_deg = v, deg
            if not (matched >> v) & 1:
                nbrs = local[v] & active & ~matched & ~(1 << v)
                if nbrs:
                    u = (nbrs & -nbrs).bit_length() - 1
                    matched |= (1 << v) | (1 << u)
                    bound += 1
        if pick_deg == 0:
            if taken < best:
                best = taken
            return
        if taken + bound >= best:
            return
        # Branch 1: v in the cover. Branch 2: all neighbours in.
        search(active & ~(1 << pick), taken + 1)
        nbrs = local[pick] & active
        search(active & ~nbrs & ~(1 << pick),
               taken + bin(nbrs).count("1"))

    search((1 << n) - 1, 0)
    return best


def component_cover(nodes, adj):
    """Minimum vertex cover size of one connected component."""
    if len(nodes) <= 1:
        return 0
    if len(nodes) == 2:
        return 1

    # Bipartite test (also yields the 2-colouring for matching).
    colour = {nodes[0]: 0}
    stack = [nodes[0]]
    bipartite = True
    while stack and bipartite:
        u = stack.pop()
        m = adj[u]
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if v not in colour:
                colour[v] = colour[u] ^ 1
                stack.append(v)
            elif colour[v] == colour[u]:
                bipartite = False
                break
    if bipartite and len(colour) == len(nodes):
        return bipartite_cover(nodes, adj, colour)

    # Sparse non-bipartite components: branch-and-reduce beats the
    # complement-clique search, whose colouring bound weakens as the
    # complement gets dense. Dense ones go the clique route below.
    edges = sum(bin(adj[v]).count("1") for v in nodes) // 2
    if edges <= 3 * len(nodes):
        return sparse_cover(nodes, adj)

    # General case: cover = |V| - alpha, alpha = max clique of complement.
    index = {v: i for i, v in enumerate(nodes)}
    n = len(nodes)
    full = (1 << n) - 1
    comp_adj = [0] * n
    for v in nodes:
        i = index[v]
        neighbours = 0
        m = adj[v]
        while m:
            lsb = m & -m
            neighbours |= 1 << index[lsb.bit_length() - 1]
            m ^= lsb
        comp_adj[i] = full & ~neighbours & ~(1 << i)
    return n - max_clique_size(comp_adj, n)


def min_vertex_cover(n, adj):
    """Minimum vertex cover size of a graph given by adjacency masks."""
    remaining = 0
    for v in range(n):
        if adj[v]:
            remaining |= 1 << v
    total = 0
    while remaining:
        # Extract one connected component.
        seed = (remaining & -remaining).bit_length() - 1
        comp_mask = 1 << seed
        frontier = comp_mask
        while frontier:
            nxt = 0
            m = frontier
            while m:
                lsb = m & -m
                nxt |= adj[lsb.bit_length() - 1]
                m ^= lsb
            frontier = nxt & remaining & ~comp_mask
            comp_mask |= frontier
        remaining &= ~comp_mask
        nodes = []
        m = comp_mask
        while m:
            lsb = m & -m
            nodes.append(lsb.bit_length() - 1)
            m ^= lsb
        total += component_cover(nodes, adj)
    return total


def solve(data):
    """Solve one input blob (bytes) and return the output text."""
    nums = iter(map(int, data.split()))
    try:
        t = next(nums)
    except StopIteration:
        return ""
    out = []
    for _ in range(t):
        try:
            n = next(nums)
            m = next(nums)
        except StopIteration:
            break
        adj = [0] * n
        forced = 0  # vertices with a self-loop must be in the cover
        for _ in range(m):
            try:
                u = next(nums)
                v = next(nums)
            except StopIteration:
                break
            if u == v:
                forced |= 1 << u
            elif 0 <= u < n and 0 <= v < n:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        cover = bin(forced).count("1")
        if forced:
            keep = [v for v in range(n) if not (forced >> v) & 1]
            remap = {v: i for i, v in enumerate(keep)}
            sub_adj = [0] * len(keep)
            for v in keep:
                mask = 0
                mm = adj[v] & ~forced
                while mm:
                    lsb = mm & -mm
                    mask |= 1 << remap[lsb.bit_length() - 1]
                    mm ^= lsb
                sub_adj[remap[v]] = mask
            cover += min_vertex_cover(len(keep), sub_adj)
        else:
            cover += min_vertex_cover(n, adj)
        out.append(str(cover))
    return "\n".join(out) + ("\n" if out else "")


def main():
    in_dir = "/input"
    if os.path.isdir(in_dir):
        names = sorted(
            name
            for name in os.listdir(in_dir)
            if os.path.isfile(os.path.join(in_dir, name))
        )
    else:
        names = []
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                result = solve(fh.read())
            stem = name[:-3] if name.endswith(".in") else name
            with open(os.path.join("/output", stem + ".out"), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
