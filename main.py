import os


def independence_number(comp, adj):
    """Exact independence number of the graph on the vertex set `comp`
    (a bitmask), with adjacency bitmasks `adj`.

    Solved as a maximum clique in the complement graph with a
    Tomita-style branch and bound.  Candidates are greedily coloured
    in the complement -- a colour class there is a clique in the
    original graph, so the colour of a candidate bounds how many more
    independent vertices any branch through it can still add.  The
    colouring itself is done with bitmask operations: one colour
    class at a time, each step deleting the chosen vertex's
    complement-neighbours from the class candidates."""
    cadj = [0] * 40
    verts = []
    m = comp
    while m:
        b = m & -m
        v = b.bit_length() - 1
        verts.append(v)
        cadj[v] = comp & ~adj[v] & ~b
        m ^= b

    # Greedy independent set, smallest degree first: a lower bound
    # that lets weak branches die at once.
    best = 0
    blocked = 0
    for _, v in sorted((adj[v].bit_count(), v) for v in verts):
        if not (blocked >> v) & 1:
            best += 1
            blocked |= adj[v] | (1 << v)

    def colour_sort(pool):
        ordered = []
        colours = []
        append_v = ordered.append
        append_c = colours.append
        colour = 0
        while pool:
            colour += 1
            rest = pool
            while rest:
                b = rest & -rest
                v = b.bit_length() - 1
                append_v(v)
                append_c(colour)
                pool ^= b
                rest &= ~cadj[v]
                rest &= ~b
        return ordered, colours

    def expand(depth, pool, cands, colours):
        nonlocal best
        for i in range(len(cands) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = cands[i]
            pool &= ~(1 << v)
            new = pool & cadj[v]
            if new:
                ordered, new_colours = colour_sort(new)
                expand(depth + 1, new, ordered, new_colours)
            elif depth + 1 > best:
                best = depth + 1

    ordered, colours = colour_sort(comp)
    expand(0, comp, ordered, colours)
    return best


def relabelled_alpha(comp, adj):
    """Independence number after renumbering the component's vertices
    by decreasing complement degree (increasing original degree).
    The colouring picks the lowest-numbered candidate first, so this
    ordering makes the greedy colour classes -- and hence the bound
    -- noticeably tighter on irregular sparse graphs."""
    verts = []
    m = comp
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    verts.sort(key=lambda v: (adj[v] & comp).bit_count())
    index = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    new_adj = [0] * n
    for v in verts:
        mask = 0
        nbrs = adj[v] & comp
        while nbrs:
            b = nbrs & -nbrs
            mask |= 1 << index[b.bit_length() - 1]
            nbrs ^= b
        new_adj[index[v]] = mask
    return independence_number((1 << n) - 1, new_adj)


def sparse_alpha(comp, adj):
    """Independence number by branching on a vertex of most neighbours
    (take it, or leave it), always taking vertices with at most one
    neighbour left.  Wins on very sparse graphs, where that reduction
    cascades; memoised on the remaining vertex set."""
    memo = {}

    def solve(mask):
        add = 0
        while mask:
            # take every vertex with at most one neighbour left
            m = mask
            taken = -1
            while m:
                b = m & -m
                v = b.bit_length() - 1
                if (adj[v] & mask).bit_count() <= 1:
                    taken = v
                    break
                m ^= b
            if taken < 0:
                break
            add += 1
            mask &= ~(adj[taken] | (1 << taken))
        if not mask:
            return add
        hit = memo.get(mask)
        if hit is not None:
            return add + hit
        # branch on a vertex of most neighbours left
        m = mask
        branch = -1
        branch_deg = -1
        while m:
            b = m & -m
            v = b.bit_length() - 1
            d = (adj[v] & mask).bit_count()
            if d > branch_deg:
                branch_deg = d
                branch = v
            m ^= b
        take = 1 + solve(mask & ~(adj[branch] | (1 << branch)))
        leave = solve(mask & ~(1 << branch))
        result = take if take > leave else leave
        memo[mask] = result
        return add + result

    return solve(comp)


def bipartite_cover(left_mask, adj):
    """Minimum vertex cover of a bipartite graph equals its maximum
    matching (Koenig's theorem).  Augmenting-path search from the
    left colour class, smallest degree first; at most 40 vertices,
    so the simple version is plenty."""
    left = []
    m = left_mask
    while m:
        b = m & -m
        left.append(b.bit_length() - 1)
        m ^= b
    left.sort(key=lambda v: adj[v].bit_count())
    match_r = {}

    def augment(v, seen):
        nbrs = adj[v]
        while nbrs:
            b = nbrs & -nbrs
            u = b.bit_length() - 1
            nbrs ^= b
            if u in seen:
                continue
            seen.add(u)
            w = match_r.get(u)
            if w is None or augment(w, seen):
                match_r[u] = v
                return True
        return False

    size = 0
    for v in left:
        if augment(v, set()):
            size += 1
    return size


def cover_size(n, adj):
    """Exact minimum vertex cover size of one graph, component by
    component.  Components are peeled off with bitmask frontiers,
    which also two-colours them: a bipartite component is settled by
    matching, any other by the branch-and-bound above."""
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    total = 0
    unseen = active
    while unseen:
        seed = unseen & -unseen
        comp = 0
        left_mask = 0
        layer = seed
        parity = 0
        bipartite = True
        while layer:
            comp |= layer
            if parity == 0:
                left_mask |= layer
            nxt = 0
            m = layer
            while m:
                b = m & -m
                v = b.bit_length() - 1
                if adj[v] & layer:
                    bipartite = False
                nxt |= adj[v]
                m ^= b
            layer = nxt & unseen & ~comp
            parity ^= 1
        unseen &= ~comp
        size = comp.bit_count()
        if bipartite:
            total += bipartite_cover(left_mask, adj)
            continue
        # Pick the search that suits this component's density.
        twice_edges = 0
        degs = []
        m = comp
        while m:
            b = m & -m
            d = (adj[b.bit_length() - 1] & comp).bit_count()
            degs.append(d)
            twice_edges += d
            m ^= b
        avg_deg = twice_edges / size
        if avg_deg <= 4 and min(degs) <= 1:
            # Leaves make the sparse branching cascade; a leafless
            # sparse graph (a cubic one, say) is better coloured.
            alpha = sparse_alpha(comp, adj)
        elif avg_deg <= 16 and max(degs) - min(degs) > 2:
            alpha = relabelled_alpha(comp, adj)
        else:
            alpha = independence_number(comp, adj)
        total += size - alpha
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    pos = 1
    answers = []
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(cover_size(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    main()
