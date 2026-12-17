import os

BITS = [1 << i for i in range(64)]


def greedy_is(comp, adj):
    # Independent set found scanning vertices in increasing-degree order;
    # a lower bound for the independence number.
    verts = []
    m = comp
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    deg = [0] * 64
    for v in verts:
        deg[v] = (adj[v] & comp).bit_count()
    verts.sort(key=deg.__getitem__)
    blocked = 0
    taken = 0
    for v in verts:
        if not blocked >> v & 1:
            taken += 1
            blocked |= adj[v] | BITS[v]
    return taken


def alpha_sparse(comp, adj):
    # Exact independence number by branch and bound on the original graph.
    # A vertex of degree at most one is always taken.  A vertex of degree
    # two whose neighbours are adjacent is always taken; if its neighbours
    # are not adjacent, some optimum takes the vertex or both neighbours.
    # Otherwise branch on a vertex of maximum degree.
    best = [greedy_is(comp, adj)]

    def rec(mask, cur):
        while True:
            if not mask:
                if cur > best[0]:
                    best[0] = cur
                return
            if cur + mask.bit_count() <= best[0]:
                return
            pick = -1
            pick_deg = -1
            low = -1
            low_deg = 3
            m = mask
            while m:
                b = m & -m
                v = b.bit_length() - 1
                d = (adj[v] & mask).bit_count()
                if d <= 1:
                    low, low_deg = v, d
                    break
                if d == 2 and low_deg > 2:
                    low, low_deg = v, 2
                if d > pick_deg:
                    pick_deg, pick = d, v
                m ^= b
            if low_deg <= 1:
                mask &= ~(BITS[low] | adj[low])
                cur += 1
                continue
            if low_deg == 2:
                nb = adj[low] & mask
                a = (nb & -nb).bit_length() - 1
                b2 = (nb & (nb - 1)).bit_length() - 1
                if adj[a] >> b2 & 1:
                    mask &= ~(BITS[low] | adj[low])
                    cur += 1
                    continue
                rec(mask & ~(BITS[low] | nb | adj[a] | adj[b2]), cur + 2)
                mask &= ~(BITS[low] | nb)
                cur += 1
                continue
            b = BITS[pick]
            rec(mask & ~(b | adj[pick]), cur + 1)
            mask &= ~b

    rec(comp, 0)
    return best[0]


def alpha_clique(comp, adj):
    # Exact independence number as a maximum clique of the complement
    # graph, MCS style: greedy colouring bound, branch from the vertex
    # of highest colour downwards.  Vertices are packed with their
    # colour as v | colour << 6.  Each colour class is tracked as a
    # mask so the remaining set updates once per class, closed
    # adjacency removes a vertex and its complement-neighbours in one
    # operation, and the order array is preallocated, not appended to;
    # measured about an eighth less CPU than the plain form across
    # regular, medium, dense, sparse and planted graph families.
    cadj = [0] * 64
    closed = [0] * 64
    m = comp
    while m:
        b = m & -m
        v = b.bit_length() - 1
        cadj[v] = comp & ~adj[v] & ~b
        closed[v] = cadj[v] | b
        m ^= b
    best = [greedy_is(comp, adj)]

    def expand(p, cur, cadj=cadj, closed=closed, best=best):
        order = [0] * p.bit_count()
        oi = 0
        colour = 0
        rest = p
        while rest:
            colour += 1
            avail = rest
            tag = colour << 6
            cmask = 0
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order[oi] = v | tag
                oi += 1
                cmask |= b
                avail &= ~closed[v]
            rest &= ~cmask
        bound = best[0]
        lim = bound - cur
        for i in range(oi - 1, -1, -1):
            x = order[i]
            if (x >> 6) <= lim:
                return
            v = x & 63
            newp = p & cadj[v]
            if newp:
                expand(newp, cur + 1)
                if best[0] > bound:
                    bound = best[0]
                    lim = bound - cur
            elif cur + 1 > bound:
                bound = cur + 1
                best[0] = bound
                lim = bound - cur
            p &= ~(1 << v)

    expand(comp, 0)
    return best[0]


def cover_bipartite(comp, adj):
    # Minimum vertex cover via Koenig's theorem (size of a maximum
    # matching, Hopcroft-Karp), or None when the component is not
    # bipartite.  Colour classes are found by bitmask frontier expansion.
    seed = comp & -comp
    side0 = seed
    side1 = 0
    seen = seed
    frontier = seed
    flip = False
    while frontier:
        nb = 0
        f = frontier
        while f:
            b = f & -f
            nb |= adj[b.bit_length() - 1]
            f ^= b
        nb &= comp
        if nb & (side1 if flip else side0):
            return None
        nxt = nb & ~seen
        if flip:
            side0 |= nxt
        else:
            side1 |= nxt
        seen |= nxt
        frontier = nxt
        flip = not flip
    if side0.bit_count() > side1.bit_count():
        side0, side1 = side1, side0
    left = []
    m = side0
    while m:
        b = m & -m
        left.append(b.bit_length() - 1)
        m ^= b
    nbrs = {}
    for u in left:
        lst = []
        nb = adj[u] & comp
        while nb:
            b = nb & -nb
            lst.append(b.bit_length() - 1)
            nb ^= b
        nbrs[u] = lst
    match_l = {}
    match_r = {}
    dist = {}

    def bfs():
        queue = []
        for u in left:
            if u not in match_l:
                dist[u] = 0
                queue.append(u)
            else:
                dist[u] = -1
        found = False
        for u in queue:
            for w in nbrs[u]:
                mu = match_r.get(w)
                if mu is None:
                    found = True
                elif dist[mu] < 0:
                    dist[mu] = dist[u] + 1
                    queue.append(mu)
        return found

    def dfs(u):
        for w in nbrs[u]:
            mu = match_r.get(w)
            if mu is None or (dist[mu] == dist[u] + 1 and dfs(mu)):
                match_l[u] = w
                match_r[w] = u
                return True
        dist[u] = -1
        return False

    matching = 0
    while bfs():
        for u in left:
            if u not in match_l and dfs(u):
                matching += 1
    return matching


def cover_component(comp, adj):
    k = comp.bit_count()
    if k <= 2:
        return k - 1
    twice_edges = 0
    dmin = 64
    m = comp
    while m:
        b = m & -m
        d = (adj[b.bit_length() - 1] & comp).bit_count()
        twice_edges += d
        if d < dmin:
            dmin = d
        m ^= b
    avg = twice_edges / k
    if 2.0 <= avg <= 14.0:
        ans = cover_bipartite(comp, adj)
        if ans is not None:
            return ans
    # Low-degree vertices let the sparse branch-and-bound cascade its
    # degree-0/1/2 reductions; otherwise the complement-clique search
    # with its colouring bound is faster.
    if avg < 3.4 or (avg < 9.0 and dmin <= 2):
        return k - alpha_sparse(comp, adj)
    return k - alpha_clique(comp, adj)


def cover_size(n, adj):
    live = 0
    for v in range(n):
        if adj[v]:
            live |= BITS[v]
    total = 0
    rest = live
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = adj[seed.bit_length() - 1] & rest
        while frontier:
            comp |= frontier
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & rest & ~comp
        rest &= ~comp
        total += cover_component(comp, adj)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(in_dir + "/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    pos = 1
    bits = BITS
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        answers.append(str(cover_size(n, adj)))
    with open(out_dir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(answers) + "\n")


main()
