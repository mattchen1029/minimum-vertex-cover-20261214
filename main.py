# Exact minimum vertex cover for batches of up to 64 graphs (N <= 40).
#
# A minimum vertex cover is the complement of a maximum independent set,
# so each graph is solved as alpha(G) and answered as N - alpha(G).
# Leaves are stripped first (some maximum independent set contains
# every leaf), which shrinks random sparse graphs to a small kernel,
# and the remainder is split into connected components (alpha adds
# over components, which also tames disjoint unions).  Sparse
# components use
# branch-and-reduce on the independent set: every leaf (or isolated
# vertex) can be taken, otherwise branch on a highest-degree vertex,
# taking it or leaving it.  Denser components are solved as a maximum
# clique in the complement graph with a greedy-colouring bound
# (Tomita-style branch and bound over bitmasks), which prunes far
# harder once the average degree grows.  All adjacency is kept in
# Python ints, so neighbourhood operations are single big-int ops.

import os
import sys


def alpha_sparse(adj, mask):
    """Maximum independent set size of a sparse induced subgraph."""
    count = 0
    while mask:
        # One scan: collect leaves/isolated vertices and the
        # highest-degree vertex in case we have to branch.
        leaves = 0
        leaf_neighbours = 0
        branch_v = -1
        branch_nb = 0
        branch_deg = -1
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            nb = adj[v] & mask
            deg = nb.bit_count()
            if deg <= 1:
                leaves |= lsb
                leaf_neighbours |= nb
            elif deg > branch_deg:
                branch_deg = deg
                branch_v = v
                branch_nb = nb
        if leaves:
            # Some maximum independent set contains every leaf, except
            # that a two-vertex component contributes one, not two:
            # leaves whose neighbour is also a leaf form such pairs.
            paired = leaves & leaf_neighbours
            count += leaves.bit_count() - (paired.bit_count() // 2)
            mask &= ~(leaves | leaf_neighbours)
            continue
        # Branch: take the busiest vertex (and drop its neighbours),
        # or leave it out entirely.
        bit = 1 << branch_v
        take = 1 + alpha_sparse(adj, mask & ~(bit | branch_nb))
        leave = alpha_sparse(adj, mask & ~bit)
        return count + (take if take > leave else leave)
    return count


def alpha_dense(adj, comp, verts, degrees):
    """Maximum independent set size via max clique in the complement.

    Vertices are relabelled in ascending-degree order first: in the
    complement that is descending degree, so the greedy colouring
    below meets the most constrained vertices first and its bound
    comes out noticeably tighter on irregular graphs.
    """
    order = [v for _, v in sorted(zip(degrees, verts))]
    size = len(order)
    if sum(degrees) <= 12 * size:
        # Relabel: translating adjacency costs one step per edge,
        # which pays for itself in a tighter colouring bound until
        # the graph gets really dense.
        pos = {v: i for i, v in enumerate(order)}
        full = (1 << size) - 1
        comp_adj = [0] * size   # complement adjacency, new labels
        own_adj = [0] * size    # original adjacency, new labels
        for i, v in enumerate(order):
            nb = adj[v] & comp
            translated = 0
            while nb:
                lsb = nb & -nb
                translated |= 1 << pos[lsb.bit_length() - 1]
                nb ^= lsb
            own_adj[i] = translated
            comp_adj[i] = full ^ translated ^ (1 << i)
        labels = list(range(size))
    else:
        # Very dense: alpha is small and the colouring bound is
        # already decisive, so keep the original labels and build
        # complement adjacency with one mask operation per vertex.
        full = comp
        comp_adj = [0] * 40
        for v in verts:
            comp_adj[v] = comp ^ adj[v] ^ (1 << v)
        own_adj = adj
        labels = order

    # Lower bound from a few cheap greedy independent sets in the
    # degree order (forward, reverse, and stride orders, each then
    # filled in).  A good incumbent lets the colouring bound prune
    # the search almost immediately on structured graphs.
    best = 0
    for seq in (labels, labels[::-1], labels[::2], labels[1::2]):
        taken = 0
        count = 0
        for i in seq:
            if not own_adj[i] & taken:
                taken |= 1 << i
                count += 1
        for i in labels:
            if not (taken >> i) & 1 and not own_adj[i] & taken:
                taken |= 1 << i
                count += 1
        if count > best:
            best = count

    def expand(candidates, depth):
        nonlocal best
        # Greedy colouring of the complement graph.  Each colour class
        # is a clique in the original graph, so a vertex coloured c
        # can extend the current clique by at most c.  Vertices and
        # colours are packed into one list of ints (colour << 6 | v).
        order = []
        rest = candidates
        colour = 0
        while rest:
            colour += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append((colour << 6) | v)
                rest &= ~lsb
                avail &= ~lsb
                avail &= ~comp_adj[v]
        # Try the most promising (highest-coloured) vertices first;
        # once the bound cannot beat the incumbent, nothing earlier
        # in the list can either.
        for i in range(len(order) - 1, -1, -1):
            packed = order[i]
            if depth + (packed >> 6) <= best:
                return
            v = packed & 63
            nxt = candidates & comp_adj[v]
            if nxt:
                expand(nxt, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            candidates &= ~(1 << v)

    expand(full, 0)
    return best


def alpha(adj, n):
    """Maximum independent set size: strip leaves, then per component."""
    mask = (1 << n) - 1
    total = 0
    # Kernelise: repeatedly take every leaf (and isolated vertex).
    # This is the same reduction alpha_sparse applies while branching;
    # doing it up front also shrinks the input to the dense solver,
    # whose colouring bound is weak on graphs full of leaves.
    while mask:
        leaves = 0
        leaf_neighbours = 0
        m = mask
        while m:
            lsb = m & -m
            m ^= lsb
            nb = adj[lsb.bit_length() - 1] & mask
            if nb & (nb - 1) == 0:
                leaves |= lsb
                leaf_neighbours |= nb
        if not leaves:
            break
        paired = leaves & leaf_neighbours
        total += leaves.bit_count() - (paired.bit_count() // 2)
        mask &= ~(leaves | leaf_neighbours)
    while mask:
        # Grow one connected component by frontier expansion.
        seed = mask & -mask
        comp = seed
        frontier = seed
        verts = []
        while frontier:
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                v = lsb.bit_length() - 1
                f ^= lsb
                verts.append(v)
                nxt |= adj[v]
            frontier = nxt & mask & ~comp
            comp |= frontier
        mask &= ~comp
        size = len(verts)
        if size == 1:
            total += 1
            continue
        degrees = [(adj[v] & comp).bit_count() for v in verts]
        if sum(degrees) <= 3 * size:
            total += alpha_sparse(adj, comp)
        else:
            total += alpha_dense(adj, comp, verts, degrees)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        while pos < end:
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(n - alpha(adj, n)))
    return "\n".join(out) + "\n"


def main():
    # Graded runs put the single batch in /input/<id>.in and read the
    # answers from /output/<id>.out.  With no such file (the listing's
    # sample check), fall back to stdin/stdout.
    try:
        names = [name for name in os.listdir("/input")
                 if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            result = solve(f.read())
        try:
            out = open("/output/" + name[:-3] + ".out", "w")
        except OSError:
            os.makedirs("/output", exist_ok=True)
            out = open("/output/" + name[:-3] + ".out", "w")
        with out:
            out.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
