"""Fast exact minimum vertex cover for batches of small graphs (N <= 40).

Per connected component the solver picks a formulation by structure:
  * bipartite          -> Koenig: tau = maximum matching size
  * dense              -> Tomita max-clique branch and bound on the
                          complement graph (alpha = omega(complement))
  * sparse / medium    -> maximum independent set branch and bound with
                          leaf/isolated reductions, a greedy clique-cover
                          bound and a matching bound (tau = n - alpha)
All graph state is held in Python-int bitmasks; duplicate edges collapse
through the OR used to build adjacency.
"""

import os


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def greedy_independent_sets(adj, verts):
    """Best maximal independent set over a few deterministic orderings."""
    best = 0
    orders = [verts, verts[::-1]]
    # Deterministic pseudo-random shuffles (LCG) for extra incumbents.
    state = 0x9E3779B9 ^ len(verts)
    for _ in range(24 if len(verts) >= 30 else 6):
        order = verts[:]
        for i in range(len(order) - 1, 0, -1):
            state = (state * 1103515245 + 12345) & 0x7FFFFFFF
            j = state % (i + 1)
            order[i], order[j] = order[j], order[i]
        orders.append(order)
    for order in orders:
        chosen = 0
        blocked = 0
        size = 0
        for v in order:
            bit = 1 << v
            if not blocked & bit:
                chosen |= bit
                blocked |= bit | adj[v]
                size += 1
        if size > best:
            best = size
    return best


def mis_alpha(adj, mask):
    """Exact independence number of the subgraph induced by mask."""
    verts = list(bits(mask))
    best = [greedy_independent_sets(adj, verts)]

    def clique_cover_bound(p, limit):
        # Partition p into greedy cliques; count is an upper bound on alpha.
        # Vertices are degree-sorted, so the lowest set bit is a good seed.
        count = 0
        rest = p
        while rest:
            count += 1
            if count > limit:
                return count
            low = rest & -rest
            v = low.bit_length() - 1
            rest ^= low
            cand = adj[v] & rest
            while cand:
                low = cand & -cand
                v = low.bit_length() - 1
                rest ^= low
                cand &= adj[v]
        return count

    def matching_bound(p):
        # alpha <= |p| - (size of any matching in p)
        matched = 0
        size = 0
        rest = p
        while rest:
            low = rest & -rest
            v = low.bit_length() - 1
            rest ^= low
            if matched & low:
                continue
            nbrs = adj[v] & rest & ~matched
            if nbrs:
                u_bit = nbrs & -nbrs
                matched |= low | u_bit
                size += 1
        return p.bit_count() - size

    memo = {}

    def search(p, cur):
        if cur + p.bit_count() <= best[0]:
            return
        # Reductions: isolated vertices and leaves can always be taken
        # into some maximum independent set (leaf excludes its neighbour).
        # The same scan tracks a maximum-degree vertex for branching.
        branch_v = -1
        branch_deg = -1
        while p:
            reduced = False
            rest = p
            while rest:
                low = rest & -rest
                v = low.bit_length() - 1
                rest ^= low
                nbrs = adj[v] & p
                if not nbrs:
                    cur += 1
                    p ^= low
                    reduced = True
                elif not nbrs & (nbrs - 1):
                    cur += 1
                    p &= ~(low | nbrs)
                    reduced = True
                    break
                else:
                    deg = nbrs.bit_count()
                    if deg > branch_deg:
                        branch_deg = deg
                        branch_v = v
            if not reduced:
                break
            branch_deg = -1
        if not p:
            if cur > best[0]:
                best[0] = cur
            return
        if cur + p.bit_count() <= best[0]:
            return
        if memo.get(p, -1) >= cur:
            return
        memo[p] = cur
        limit = best[0] - cur
        if clique_cover_bound(p, limit) <= limit:
            return
        # A matching has at most |p|/2 edges, so its bound can only prune
        # when limit >= |p|/2; skip the scan otherwise.
        if 2 * limit >= p.bit_count() and matching_bound(p) <= limit:
            return
        # Branch on a maximum-degree vertex: take it, or drop it.
        v_bit = 1 << branch_v
        search(p & ~(v_bit | adj[branch_v]), cur + 1)
        search(p & ~v_bit, cur)

    search(mask, 0)
    return best[0]


def clique_alpha(adj, verts):
    """Alpha via Tomita max-clique search on the complement graph."""
    k = len(verts)
    index = {v: i for i, v in enumerate(verts)}
    comp = [0] * k
    full = (1 << k) - 1
    for i, v in enumerate(verts):
        nbrs = 0
        for u in bits(adj[v]):
            j = index.get(u)
            if j is not None:
                nbrs |= 1 << j
        comp[i] = full & ~nbrs & ~(1 << i)
    best = [greedy_independent_sets(adj, verts)]

    def colour_sort(cands):
        # Greedy colouring of the complement; returns vertices ordered by
        # colour with their colour numbers (the Tomita bound).
        classes = []  # masks of vertices sharing a colour
        members_of = []
        for v in cands:
            bit = 1 << v
            for c, members in enumerate(classes):
                if not comp[v] & members:
                    classes[c] = members | bit
                    members_of[c].append(v)
                    break
            else:
                classes.append(bit)
                members_of.append([v])
        ordered = []
        colours = []
        for c, members in enumerate(members_of):
            ordered.extend(members)
            colours.extend([c + 1] * len(members))
        return ordered, colours

    def expand(size, cands, colours):
        for i in range(len(cands) - 1, -1, -1):
            if size + colours[i] <= best[0]:
                return
            v = cands[i]
            nbr_mask = comp[v]
            nxt = [u for u in cands[:i] if nbr_mask >> u & 1]
            if nxt:
                nxt, nxt_colours = colour_sort(nxt)
                expand(size + 1, nxt, nxt_colours)
            elif size + 1 > best[0]:
                best[0] = size + 1

    comp_degree = [mask.bit_count() for mask in comp]
    start = sorted(range(k), key=comp_degree.__getitem__)
    ordered, colours = colour_sort(start)
    expand(0, ordered, colours)
    return best[0]


def bipartite_tau(adj, mask):
    """Minimum vertex cover size if the component is bipartite, else None."""
    colour = [0, 0]
    seen = 0
    start = mask & -mask
    frontier = start
    seen |= start
    side = 0
    while frontier:
        colour[side] |= frontier
        nbrs = 0
        for v in bits(frontier):
            nbrs |= adj[v]
        nbrs &= mask
        if nbrs & colour[side]:
            return None
        frontier = nbrs & ~seen
        seen |= frontier
        side ^= 1
    # Koenig: tau equals the size of a maximum matching (Kuhn's algorithm
    # on the smaller colour class; k <= 40 so this is plenty fast).
    left = list(bits(colour[0]))
    right = list(bits(colour[1]))
    if len(left) > len(right):
        left, right = right, left
    match_right = {}

    def augment(v, visited):
        for u in bits(adj[v] & mask):
            if u in visited:
                continue
            visited.add(u)
            if u not in match_right or augment(match_right[u], visited):
                match_right[u] = v
                return True
        return False

    matching = 0
    for v in left:
        if augment(v, set()):
            matching += 1
    return matching


def component_tau(adj, mask):
    size = mask.bit_count()
    if size <= 2:
        return size - 1 if size == 2 else 0
    tau = bipartite_tau(adj, mask)
    if tau is not None:
        return tau
    degree_sum = 0
    for v in bits(mask):
        degree_sum += (adj[v] & mask).bit_count()
    avg_degree = degree_sum / size
    if avg_degree >= 11.0:
        alpha = clique_alpha(adj, list(bits(mask)))
    else:
        alpha = mis_alpha(adj, mask)
    return size - alpha


def solve_graph(n, adj):
    active = [v for v in range(n) if adj[v]]
    if not active:
        return 0
    # Relabel active vertices by descending degree; bit order then doubles
    # as a degree heuristic everywhere below.
    active.sort(key=lambda v: -adj[v].bit_count())
    relabel = {v: i for i, v in enumerate(active)}
    radj = [0] * len(active)
    for old, new in relabel.items():
        mask = 0
        for u in bits(adj[old]):
            mask |= 1 << relabel[u]
        radj[new] = mask
    remaining = (1 << len(active)) - 1
    total = 0
    while remaining:
        # Extract one connected component by mask BFS.
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        while frontier:
            nbrs = 0
            for v in bits(frontier):
                nbrs |= radj[v]
            frontier = nbrs & remaining & ~comp
            comp |= frontier
        remaining &= ~comp
        total += component_tau(radj, comp)
    return total


def main():
    if os.path.isdir("/input"):
        in_dir, out_dir = "/input", "/output"
    else:
        in_dir, out_dir = "input", "output"
    names = sorted(name for name in os.listdir(in_dir) if name.endswith(".in"))
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as handle:
            numbers = iter(map(int, handle.read().split()))
        answers = []
        for _ in range(next(numbers)):
            n = next(numbers)
            m = next(numbers)
            adj = [0] * n
            for _ in range(m):
                u = next(numbers)
                v = next(numbers)
                adj[u] |= 1 << v
                adj[v] |= 1 << u
            answers.append(str(solve_graph(n, adj)))
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as handle:
            handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
