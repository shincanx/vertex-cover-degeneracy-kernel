import os
import sys
sys.setrecursionlimit(10000)


def solve_one(n, adj):
    # adj: list of neighbour bitmasks. Returns size of a minimum vertex cover.
    mask = (1 << n) - 1
    deg = [a.bit_count() for a in adj]
    ans = 0

    # Leaf peeling: a degree-1 vertex v with neighbour u forces u into some
    # minimum cover; isolated vertices are never needed.
    stack = [i for i in range(n) if deg[i] <= 1]
    while stack:
        v = stack.pop()
        bit_v = 1 << v
        if not mask & bit_v:
            continue
        nb = adj[v] & mask
        if not nb:
            mask &= ~bit_v
            continue
        if nb & (nb - 1):
            continue  # degree grew? cannot, but stay safe
        u = nb.bit_length() - 1
        ans += 1
        removed = bit_v | (1 << u)
        # neighbours of u lose one degree
        rest = adj[u] & mask & ~removed
        mask &= ~removed
        while rest:
            lsb = rest & -rest
            w = lsb.bit_length() - 1
            deg[w] -= 1
            if deg[w] <= 1:
                stack.append(w)
            rest ^= lsb
    if not mask:
        return ans

    # Solve each connected component of the remaining core separately.
    # One layered BFS per component also settles bipartiteness: in a BFS
    # layering an odd cycle exists iff some layer contains an edge, i.e.
    # the neighbours of a frontier meet the frontier itself.
    remaining = mask
    while remaining:
        seed = remaining & -remaining
        comp = seed
        left_mask = seed
        frontier = seed
        bipartite = True
        side = 0
        while frontier:
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                nxt |= adj[lsb.bit_length() - 1]
                f ^= lsb
            if nxt & frontier:
                bipartite = False
            frontier = nxt & remaining & ~comp
            comp |= frontier
            side ^= 1
            if side == 0:
                left_mask |= frontier
        remaining &= ~comp
        ans += solve_component(comp, adj, left_mask, bipartite)
    return ans


def solve_component(comp, adj, left_mask, bipartite):
    verts = []
    m = comp
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    k = len(verts)
    if k == 1:
        return 0
    if k == 2:
        return 1
    degs = [0] * 64
    edges2 = 0
    min_deg = k
    max_deg0 = 0
    for v in verts:
        d = (adj[v] & comp).bit_count()
        degs[v] = d
        edges2 += d
        if d < min_deg:
            min_deg = d
        if d > max_deg0:
            max_deg0 = d
    if edges2 == 2 * k and min_deg == 2:
        return (k + 1) // 2  # a simple cycle

    if bipartite:
        return max_matching(verts, left_mask, adj, comp)

    # General case: minimum vertex cover = k - maximum independent set,
    # and a maximum independent set is a maximum clique of the complement.
    # BBMC-style branch and bound with greedy colouring bounds on bitmasks.
    #
    # The colouring picks the lowest-numbered candidate first, so the
    # vertex numbering drives the bound quality. For sparse-to-medium
    # cores we renumber by the degeneracy (smallest-last) ordering of the
    # complement graph: repeatedly remove a vertex of maximum degree in
    # the remaining graph (minimum degree in the complement), then number
    # in reverse removal order. This tightens the colouring bound a lot
    # on regular and random cores, at O(k + m) bucket cost.
    if k >= 24 and edges2 <= 12 * k and max_deg0 - min_deg >= 8:
        # Wide degree spread (e.g. a planted cover): plain degree order
        # already separates the independent set; degeneracy ordering
        # only blurs it.
        order = sorted(verts, key=degs.__getitem__)
        pos = [0] * 64
        for i, v in enumerate(order):
            pos[v] = i
        full = (1 << k) - 1
        comp_adj = [0] * 64
        for v in verts:
            m = adj[v] & comp
            nm = 0
            while m:
                lsb = m & -m
                nm |= 1 << pos[lsb.bit_length() - 1]
                m ^= lsb
            i = pos[v]
            comp_adj[i] = full & ~nm & ~(1 << i)
        cand0 = full
        order = list(range(k))
    elif k >= 24 and edges2 <= 12 * k:
        deg = degs[:]
        buckets = [[] for _ in range(k)]
        max_deg = 0
        for v in verts:
            buckets[deg[v]].append(v)
            if deg[v] > max_deg:
                max_deg = deg[v]
        alive = comp
        removal = []
        while len(removal) < k:
            while True:
                bucket = buckets[max_deg]
                while bucket and (not alive >> bucket[-1] & 1
                                  or deg[bucket[-1]] != max_deg):
                    bucket.pop()
                if bucket:
                    break
                max_deg -= 1
            v = bucket.pop()
            removal.append(v)
            alive &= ~(1 << v)
            nb = adj[v] & alive
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                deg[u] -= 1
                buckets[deg[u]].append(u)
                nb ^= lsb
        order = removal[::-1]
        pos = [0] * 64
        for i, v in enumerate(order):
            pos[v] = i
        full = (1 << k) - 1
        comp_adj = [0] * 64
        if edges2 <= k * (k - 1) // 2:
            # Transform the sparser side (the graph itself), then complement.
            for v in verts:
                m = adj[v] & comp
                nm = 0
                while m:
                    lsb = m & -m
                    nm |= 1 << pos[lsb.bit_length() - 1]
                    m ^= lsb
                i = pos[v]
                comp_adj[i] = full & ~nm & ~(1 << i)
        else:
            for v in verts:
                m = comp & ~adj[v] & ~(1 << v)
                nm = 0
                while m:
                    lsb = m & -m
                    nm |= 1 << pos[lsb.bit_length() - 1]
                    m ^= lsb
                comp_adj[pos[v]] = nm
        cand0 = full
        order = list(range(k))
    else:
        comp_adj = [0] * 64
        for v in verts:
            comp_adj[v] = comp & ~adj[v] & ~(1 << v)
        cand0 = comp
        order = sorted(verts, key=degs.__getitem__)
    closed = [0] * 64  # complement adjacency including the vertex itself
    for v in order:
        closed[v] = comp_adj[v] | (1 << v)

    # Greedy clique seeds in the numbering order (low degree in G first)
    # give a strong initial lower bound for the independent set.
    best = 0
    for start in range(min(k, 3)):
        cand = cand0
        size = 0
        scan = order if start == 0 else order[start:] + order[:start]
        for v in scan:
            if cand >> v & 1:
                size += 1
                cand &= comp_adj[v]
                if not cand:
                    break
        if size > best:
            best = size

    def expand(size, cand):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        # Greedy colouring of cand in the complement graph: colour classes
        # are independent sets there, so the colour number bounds any clique.
        # Entries pack (colour << 6) | vertex into one int list.
        packed = []
        append = packed.append
        colour = 0
        rest = cand
        while rest:
            colour += 1
            base = colour << 6
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                append(base | v)
                rest ^= lsb
                avail &= ~closed[v]
        for i in range(len(packed) - 1, -1, -1):
            entry = packed[i]
            if size + (entry >> 6) <= best:
                return
            v = entry & 63
            new_cand = cand & comp_adj[v]
            if new_cand:
                expand(size + 1, new_cand)
            elif size + 1 > best:
                best = size + 1
            cand &= ~(1 << v)

    expand(0, cand0)
    return k - best


def max_matching(verts, left_mask, adj, comp):
    # Kuhn's algorithm; left side vertices matched into the right side.
    match_r = {}

    def try_augment(v, seen):
        nb = adj[v] & comp
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or try_augment(match_r[w], seen):
                match_r[w] = v
                return True
        return False

    # Greedy matching first; Kuhn only has to fix up the leftovers.
    matching = 0
    unmatched = []
    for v in verts:
        if left_mask >> v & 1:
            nb = adj[v] & comp
            placed = False
            while nb:
                lsb = nb & -nb
                w = lsb.bit_length() - 1
                nb ^= lsb
                if w not in match_r:
                    match_r[w] = v
                    matching += 1
                    placed = True
                    break
            if not placed:
                unmatched.append(v)
    for v in unmatched:
        if try_augment(v, set()):
            matching += 1
    return matching


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR")
    name = None
    if in_dir and os.path.isdir(in_dir):
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
        if names:
            name = sorted(names)[0]
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
    if name is None and os.path.isdir("/input"):
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
        if names:
            name = sorted(names)[0]
            in_dir = "/input"
            out_dir = out_dir or "/output"
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
    if name is None:
        data = sys.stdin.buffer.read()

    ints = list(map(int, data.split()))
    if not ints:
        return
    bits = [1 << i for i in range(64)]
    pos = 1
    out_lines = []
    for _ in range(ints[0]):
        n = ints[pos]
        m_edges = ints[pos + 1]
        pos += 2
        adj = [0] * n
        seg = ints[pos:pos + 2 * m_edges]
        pos += 2 * m_edges
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        out_lines.append(str(solve_one(n, adj)))
    text = "\n".join(out_lines) + "\n"
    if name is not None and out_dir:
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
