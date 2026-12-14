"""Exact minimum vertex cover size for a batch of undirected graphs.

Reads the batch from the single file in /input (``<id>.in``) and writes one
integer per graph to ``/output/<id>.out``.  When /input is absent or empty
(local sample check), reads standard input and writes standard output.

Method: minimum vertex cover = N - maximum independent set (MIS).
Each connected component is solved exactly by whichever exact method fits
its shape:
  * bipartite component  -> Koenig's theorem (size of a maximum matching),
  * dense component      -> MCS-style branch and bound for MIS with a
                            greedy clique-cover (colouring) bound,
  * sparse component     -> branch and bound for MIS with degree-0/1
                            reductions, a clique-cover bound, and
                            branching on a maximum-degree vertex.
All graph sets are Python integer bitmasks.  Standard library only.
"""

import os
import sys

sys.setrecursionlimit(10000)


def _greedy_independent(adj, cand):
    """Size of a greedy independent set (minimum degree first): a lower
    bound on the MIS size."""
    size = 0
    while cand:
        best_v = -1
        best_d = 100
        m = cand
        while m:
            low = m & -m
            v = low.bit_length() - 1
            m ^= low
            d = (adj[v] & cand).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
        size += 1
        cand &= ~(adj[best_v] | (1 << best_v))
    return size


def _mis_sparse(adj, cand):
    """Exact MIS size by branch and bound with reductions and a
    clique-cover bound.  Good on sparse graphs."""
    best = [_greedy_independent(adj, cand)]

    def rec(cand, cur):
        # Reductions: a vertex of degree 0 or 1 in the remaining graph can
        # always be taken into some maximum independent set (for degree 1,
        # take the leaf instead of its only neighbour).
        while cand:
            lows = []
            branch_v = -1
            branch_d = -1
            m = cand
            while m:
                low = m & -m
                v = low.bit_length() - 1
                m ^= low
                d = (adj[v] & cand).bit_count()
                if d <= 1:
                    lows.append(v)
                elif d > branch_d:
                    branch_d = d
                    branch_v = v
            if not lows:
                break
            applied = False
            for v in lows:
                bit = 1 << v
                if cand & bit:
                    nb = adj[v] & cand
                    if nb == 0 or nb & (nb - 1) == 0:
                        cur += 1
                        cand &= ~(nb | bit)
                        applied = True
            if not applied:
                break
        if not cand:
            if cur > best[0]:
                best[0] = cur
            return
        if cur + cand.bit_count() <= best[0]:
            return
        # Clique-cover bound: an independent set meets each clique at most
        # once, so partitioning the candidates into cliques bounds how
        # many more vertices can still be taken.  Stop counting as soon as
        # the bound is too weak to prune.
        limit = best[0] - cur
        rest = cand
        cliques = 0
        while rest:
            cliques += 1
            if cliques > limit:
                break
            low = rest & -rest
            v = low.bit_length() - 1
            grow = rest & adj[v]
            rest ^= low
            while grow:
                low2 = grow & -grow
                w = low2.bit_length() - 1
                rest ^= low2
                grow &= adj[w]
        if cliques <= limit:
            return
        # Branch on a maximum-degree vertex: take it, or drop it.
        # (branch_v was tracked in the last reduction scan; recompute only
        # if reductions changed the graph after that scan.)
        if branch_v < 0 or not (cand >> branch_v) & 1:
            branch_v = -1
            branch_d = -1
            m = cand
            while m:
                low = m & -m
                v = low.bit_length() - 1
                m ^= low
                d = (adj[v] & cand).bit_count()
                if d > branch_d:
                    branch_d = d
                    branch_v = v
        rec(cand & ~(adj[branch_v] | (1 << branch_v)), cur + 1)
        rec(cand & ~(1 << branch_v), cur)

    rec(cand, 0)
    return best[0]


def _mis_dense(adj, cand):
    """Exact MIS size by MCS-style branch and bound: candidates are ordered
    by a greedy clique-cover number, which bounds each branch.  Good on
    dense graphs (equivalently, maximum clique on the complement)."""
    verts = []
    m = cand
    while m:
        low = m & -m
        verts.append(low.bit_length() - 1)
        m ^= low
    best = [_greedy_independent(adj, cand)]

    def colour_sort(vs):
        # Partition into cliques of the graph; a vertex in the i-th clique
        # gets bound i+1 (an independent set takes at most one per clique).
        cliques = []
        order = []
        bounds = []
        for v in vs:
            av = adj[v]
            for i, cmask in enumerate(cliques):
                if cmask & ~av == 0:
                    cliques[i] = cmask | (1 << v)
                    order.append(v)
                    bounds.append(i + 1)
                    break
            else:
                cliques.append(1 << v)
                order.append(v)
                bounds.append(len(cliques))
        pairs = sorted(zip(bounds, order))
        return [v for _, v in pairs], [b for b, _ in pairs]

    def expand(cur, vs, bounds):
        while vs:
            if cur + bounds[-1] <= best[0]:
                return
            v = vs.pop()
            bounds.pop()
            av = adj[v]
            nxt = [u for u in vs if not (av >> u) & 1]
            if nxt:
                ordered, obounds = colour_sort(nxt)
                expand(cur + 1, ordered, obounds)
            elif cur + 1 > best[0]:
                best[0] = cur + 1

    ordered, obounds = colour_sort(verts)
    expand(0, ordered, obounds)
    return best[0]


def _bipartite_cover(adj, comp, n):
    """If the component is bipartite, return its minimum vertex cover size
    (Koenig: maximum matching size); otherwise return None."""
    colour = [-1] * n
    seed = (comp & -comp).bit_length() - 1
    colour[seed] = 0
    stack = [seed]
    left = []
    while stack:
        v = stack.pop()
        if colour[v] == 0:
            left.append(v)
        nb = adj[v] & comp
        m = nb
        while m:
            low = m & -m
            u = low.bit_length() - 1
            m ^= low
            if colour[u] < 0:
                colour[u] = colour[v] ^ 1
                stack.append(u)
            elif colour[u] == colour[v]:
                return None
    match_right = [-1] * n

    def augment(v, seen):
        m = adj[v] & comp
        while m:
            low = m & -m
            u = low.bit_length() - 1
            m ^= low
            if not seen[u]:
                seen[u] = True
                if match_right[u] < 0 or augment(match_right[u], seen):
                    match_right[u] = v
                    return True
        return False

    matching = 0
    for v in left:
        if augment(v, [False] * n):
            matching += 1
    return matching


def _cover_size(n, adj, forced):
    """Exact minimum vertex cover size.  ``forced`` is a bitmask of
    vertices carrying a self-loop (they must be in every cover)."""
    cand = ((1 << n) - 1) & ~forced
    answer = forced.bit_count()
    # Solve each connected component separately.
    while cand:
        seed_bit = cand & -cand
        comp = seed_bit
        frontier = seed_bit
        while frontier:
            reached = 0
            m = frontier
            while m:
                low = m & -m
                reached |= adj[low.bit_length() - 1]
                m ^= low
            frontier = reached & cand & ~comp
            comp |= frontier
        cand &= ~comp
        size = comp.bit_count()
        if size == 1:
            continue  # isolated vertex: never needed in a cover
        degree_sum = 0
        m = comp
        while m:
            low = m & -m
            degree_sum += (adj[low.bit_length() - 1] & comp).bit_count()
            m ^= low
        # A bipartite component has at most size^2/4 edges.
        if degree_sum * 2 <= size * size:
            bip = _bipartite_cover(adj, comp, n)
            if bip is not None:
                answer += bip
                continue
        if degree_sum >= 11 * size:
            answer += size - _mis_dense(adj, comp)
        else:
            answer += size - _mis_sparse(adj, comp)
    return answer


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    total = nums[0]
    out = []
    for _ in range(total):
        if pos + 1 >= len(nums):
            break
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        forced = 0
        for _ in range(m):
            if pos + 1 >= len(nums):
                break
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            if u == v:
                if 0 <= u < n:
                    forced |= 1 << u
            elif 0 <= u < n and 0 <= v < n:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(_cover_size(n, adj, forced)))
    return ("\n".join(out) + ("\n" if out else "")).encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    inputs = sorted(name for name in names if name.endswith(".in"))
    if inputs:
        name = inputs[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "wb") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.buffer.write(solve(data))


if __name__ == "__main__":
    main()
