"""Exact minimum vertex cover sizes for a batch of undirected graphs.

The cover size of a graph is n minus the size of a maximum independent
set (MIS), so each graph is solved as an MIS problem on bitmasks
(one Python int per adjacency row, n <= 40):

1. Split the graph into connected components and solve each apart.
2. Kernelize each component with branch-and-reduce rules that are
   exact for the MIS size: isolated vertices and leaves are taken
   (a leaf's neighbour is then excluded), degree-2 vertices in a
   triangle are taken, and other degree-2 vertices are folded --
   the vertex and its two neighbours become one synthetic vertex
   joined to all of the neighbours' other neighbours, which raises
   the MIS size by exactly one.  What remains has minimum degree
   at least three.
3. Solve the remaining core as a maximum clique in the complement
   graph with a bitset branch-and-bound (BBMC style): candidates
   are greedily coloured in the complement -- each colour class is
   a clique of the original graph, so the colour number bounds how
   much any independent set can still grow -- and branches that
   cannot beat the incumbent are pruned.  A minimum-degree greedy
   independent set seeds the incumbent.

Input is the single file in /input, output the matching file in
/output, one cover size per line.  With no /input (local sample
check) it reads standard input and writes standard output instead.
"""

from os import listdir

_bc = int.bit_count
_bl = int.bit_length


def _bbmc(adj, mask, best):
    """Exact MIS size of adj[mask]; best is a lower bound already known."""
    cl = [0] * _bl(mask)
    m = mask
    while m:
        lsb = m & -m
        v = _bl(lsb) - 1
        m ^= lsb
        cl[v] = mask & ~adj[v] & ~lsb  # neighbours in the complement

    def expand(P, depth):
        nonlocal best
        order = []
        bounds = []
        oa = order.append
        ba = bounds.append
        uncolored = P
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = _bl(lsb) - 1
                oa(v)
                ba(color)
                uncolored &= ~lsb
                avail &= ~lsb
                avail &= ~cl[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return
            v = order[i]
            new_p = P & cl[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            P &= ~(1 << v)

    expand(mask, 0)
    return best


def _greedy_lb(adj, mask):
    """Size of a greedy independent set: repeatedly take a vertex of
    minimum degree and delete its closed neighbourhood."""
    cnt = 0
    while mask:
        bv = -1
        bd = 99
        m = mask
        while m:
            lsb = m & -m
            v = _bl(lsb) - 1
            m ^= lsb
            d = _bc(adj[v] & mask)
            if d < bd:
                bd = d
                bv = v
                if bd == 0:
                    break  # an isolated vertex is always taken
        cnt += 1
        mask &= ~(adj[bv] | (1 << bv))
    return cnt


def _reduce_core(adj, mask):
    """Apply the exact reductions until minimum degree >= 3 or empty.

    Returns (adj, mask, add): every maximum independent set of the
    original graph has add more vertices than one of the core.
    Folding copies adj because it rewrites the synthetic vertex row
    and adds that vertex to its neighbours' rows; stale bits for
    removed vertices are harmless because every use is masked.
    """
    add = 0
    while True:
        if not mask:
            return adj, mask, add
        leaves = 0
        iso = 0
        deg2_v = -1
        m = mask
        while m:
            lsb = m & -m
            v = _bl(lsb) - 1
            m ^= lsb
            d = _bc(adj[v] & mask)
            if d == 0:
                iso |= lsb
            elif d == 1:
                leaves |= lsb
            elif d == 2 and deg2_v < 0:
                deg2_v = v
        if iso:
            add += _bc(iso)
            mask &= ~iso
            continue
        if leaves:
            nbrs = 0
            m = leaves
            while m:
                lsb = m & -m
                v = _bl(lsb) - 1
                m ^= lsb
                nbrs |= adj[v] & mask
            k2 = leaves & nbrs  # leaves joined to another leaf: single edges
            if k2:
                take = leaves & ~k2
                kk = k2
                while kk:
                    lsb = kk & -kk
                    v = _bl(lsb) - 1
                    u = _bl(adj[v] & mask) - 1
                    take |= lsb
                    kk &= ~lsb
                    kk &= ~(1 << u)
                add += _bc(take)
                rem = take
                m = take
                while m:
                    lsb = m & -m
                    v = _bl(lsb) - 1
                    m ^= lsb
                    rem |= adj[v] & mask
                mask &= ~rem
                continue
            # Taking every leaf at once is safe here: no two leaves
            # are adjacent, and leaves sharing a neighbour coexist.
            add += _bc(leaves)
            mask &= ~(leaves | nbrs)
            continue
        if deg2_v >= 0:
            v = deg2_v
            nb = adj[v] & mask
            a = _bl(nb & -nb) - 1
            b = _bl(nb ^ (1 << a)) - 1
            if (adj[a] >> b) & 1:
                # Triangle: some maximum independent set contains v.
                add += 1
                mask &= ~((1 << v) | (1 << a) | (1 << b))
                continue
            # Fold v, a, b into the synthetic vertex v.
            adj = adj[:]
            new_nb = (adj[a] | adj[b]) & mask & ~((1 << v) | (1 << a) | (1 << b))
            adj[v] = new_nb
            bv = 1 << v
            m = new_nb
            while m:
                lsb = m & -m
                x = _bl(lsb) - 1
                m ^= lsb
                adj[x] |= bv
            mask &= ~((1 << a) | (1 << b))
            add += 1
            continue
        return adj, mask, add


def _components(adj, rest):
    """Yield the vertex mask of each connected component inside rest."""
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            expand = 0
            m = frontier
            while m:
                bb = m & -m
                x = _bl(bb) - 1
                m ^= bb
                expand |= adj[x]
            new = expand & rest & ~comp
            comp |= new
            frontier = new
        rest &= ~comp
        yield comp


def alpha(adj, n):
    """Size of a maximum independent set of the graph adj on n vertices."""
    total = 0
    for comp in _components(adj, (1 << n) - 1):
        if comp & (comp - 1) == 0:
            total += 1
            continue
        a2, mask, add = _reduce_core(adj, comp)
        total += add
        if not mask:
            continue
        # Reductions can disconnect the core; solve the pieces apart.
        for c in _components(a2, mask):
            if c & (c - 1) == 0:
                total += 1
            else:
                total += _bbmc(a2, c, _greedy_lb(a2, c))
    return total


def main():
    try:
        name = listdir("/input")[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        out_path = "/output/" + (name[:-3] + ".out" if name.endswith(".in") else name + ".out")
    except OSError:
        import sys

        data = sys.stdin.buffer.read()
        out_path = None
    nums = list(map(int, data.split()))
    answers = []
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(n - alpha(adj, n)))
    text = "\n".join(answers) + "\n"
    if out_path is None:
        import sys

        sys.stdout.write(text)
    else:
        with open(out_path, "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
