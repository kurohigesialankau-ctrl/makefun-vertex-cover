# SPDX-License-Identifier: MIT
"""Exact minimum vertex cover size for a batch of graphs (N <= 40).

Answer = N - alpha, where alpha is the maximum independent set size.
Per connected component a hybrid exact solver is used:
  * very sparse / very dense components: branch on a maximum-degree
    vertex (include it in the independent set, or exclude it), with
    degree <= 1 reductions and memoisation over candidate bitmasks;
  * everything else: maximum clique on the complement graph with a
    greedy-colouring bound (Tomita-style branch and bound over bitmasks),
    vertices relabelled by ascending degree.
Reads the only file in /input and writes the matching .out in /output.
"""
import os
import sys

sys.setrecursionlimit(10000)


def _mis_alpha(adj, comp, cache):
    """Maximum independent set size inside candidate mask comp."""
    def mis(cand):
        taken = 0
        chosen = -1
        while cand:
            m = cand
            chosen = -1
            chosen_deg = -1
            low = -1
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & cand).bit_count()
                if d <= 1:
                    low = v
                    break
                if d > chosen_deg:
                    chosen_deg = d
                    chosen = v
            if low < 0:
                break
            taken += 1
            cand &= ~((1 << low) | adj[low])
        if not cand:
            return taken
        hit = cache.get(cand)
        if hit is not None:
            return taken + hit
        without_v = cand & ~(1 << chosen)
        a = mis(without_v)
        b = 1 + mis(without_v & ~adj[chosen])
        best = a if a >= b else b
        cache[cand] = best
        return taken + best

    return mis(comp)


def _clique_alpha(n, adj, comp, verts):
    """Maximum clique size in the complement of the component."""
    verts.sort(key=lambda v: (adj[v] & comp).bit_count())
    k = len(verts)
    full = (1 << k) - 1
    pos = [0] * n
    for i, v in enumerate(verts):
        pos[v] = i
    hadj = [0] * k
    gadj = [0] * k
    for i, v in enumerate(verts):
        gm = 0
        mm = adj[v] & comp
        while mm:
            lsb = mm & -mm
            gm |= 1 << pos[lsb.bit_length() - 1]
            mm ^= lsb
        gadj[i] = gm
        hadj[i] = full & ~gm & ~(1 << i)

    # Lower bound: greedy independent set, always taking a minimum-degree
    # vertex of what remains.
    cand = full
    best = 0
    while cand:
        m = cand
        bv = -1
        bd = 99
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (gadj[v] & cand).bit_count()
            if d < bd:
                bd = d
                bv = v
                if d == 0:
                    break
        best += 1
        cand &= ~(gadj[bv] | (1 << bv))
    best_box = [best]

    def expand(size, p):
        # Greedy colouring of the complement: same colour = clique in the
        # original graph, so the colour number bounds any clique extension.
        vc = []
        colors = []
        rest = p
        color = 0
        while rest:
            color += 1
            q = rest
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                vc.append(v)
                colors.append(color)
                rest &= ~lsb
                q &= ~lsb
                q &= ~hadj[v]
        for j in range(len(vc) - 1, -1, -1):
            if size + colors[j] <= best_box[0]:
                return
            v = vc[j]
            new_p = p & hadj[v]
            if new_p:
                expand(size + 1, new_p)
            elif size + 1 > best_box[0]:
                best_box[0] = size + 1
            p &= ~(1 << v)

    expand(0, full)
    return best_box[0]


def solve_graph(n, adj):
    remaining = 0
    alpha = 0
    for v in range(n):
        if adj[v]:
            remaining |= 1 << v
        else:
            alpha += 1  # isolated vertices are always in some maximum IS
    cache = {}
    while remaining:
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                v = lsb.bit_length() - 1
                f ^= lsb
                nxt |= adj[v]
            frontier = nxt & remaining & ~comp
            comp |= frontier
        remaining &= ~comp
        verts = []
        deg_sum = 0
        m = comp
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            verts.append(v)
            deg_sum += (adj[v] & comp).bit_count()
        k = len(verts)
        avg_deg = deg_sum / k
        if avg_deg <= 4.0 or avg_deg >= k - 6:
            alpha += _mis_alpha(adj, comp, cache)
        else:
            alpha += _clique_alpha(n, adj, comp, verts)
    return n - alpha


def main():
    try:
        names = [x for x in os.listdir('/input') if x.endswith('.in')]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open('/input/' + name, 'rb') as fh:
            data = fh.read()
        out_path = '/output/' + (name[:-3] + '.out' if name.endswith('.in')
                                  else name + '.out')
    else:
        data = sys.stdin.buffer.read()
        out_path = None
    it = iter(map(int, data.split()))
    try:
        t = next(it)
    except StopIteration:
        return
    out = []
    for _ in range(t):
        n = next(it)
        m = next(it)
        adj = [0] * n
        for _ in range(m):
            u = next(it)
            v = next(it)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    text = '\n'.join(out) + '\n'
    if out_path:
        os.makedirs('/output', exist_ok=True)
        with open(out_path, 'w') as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
