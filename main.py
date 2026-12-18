import os

# Futoshiki solver: bitmask domains, queue-driven propagation
# (singleton elimination, inequality bounds, hidden singles),
# branching on the cell with the fewest candidates left.

_cache = {}


def tables(n, full):
    t = _cache.get(n)
    if t is None:
        peers = []
        for r in range(n):
            for c in range(n):
                p = [r * n + k for k in range(n) if k != c]
                p += [k * n + c for k in range(n) if k != r]
                peers.append(p)
        units = [[r * n + c for c in range(n)] for r in range(n)]
        units += [[r * n + c for r in range(n)] for c in range(n)]
        keep_ge = [full ^ ((1 << lo) - 1) for lo in range(n + 1)]
        keep_le = [(1 << (hi - 1)) - 1 if hi else 0 for hi in range(n + 1)]
        t = (peers, units, keep_ge, keep_le)
        _cache[n] = t
    return t


def solve(n, givens, ineq):
    # ineq = (smaller_of, larger_of): smaller_of[i] = cells that must exceed i
    full = (1 << n) - 1
    peers, units, keep_ge, keep_le = tables(n, full)
    masks = [full] * (n * n)
    queue = []
    for i, v in enumerate(givens):
        if v:
            masks[i] = 1 << (v - 1)
            queue.append(i)
    # an inequality's smaller cell is never N, its larger never 1
    smaller_of, larger_of = ineq
    for i, lst in enumerate(smaller_of):
        if lst:
            masks[i] &= full ^ (1 << (n - 1))
            queue.append(i)
    for i, lst in enumerate(larger_of):
        if lst:
            masks[i] &= full ^ 1
            queue.append(i)
    if not propagate(masks, queue, peers, units, ineq, keep_ge, keep_le, full, n):
        return None
    return search(masks, peers, units, ineq, keep_ge, keep_le, full, n)


def propagate(masks, queue, peers, units, ineq, keep_ge, keep_le, full, n):
    smaller_of, larger_of = ineq
    if len(queue) > 1:
        queue = list(dict.fromkeys(queue))
    inq = bytearray(len(masks))
    for i in queue:
        inq[i] = 1
    head = 0
    while True:
        while head < len(queue):
            i = queue[head]
            head += 1
            inq[i] = 0
            m = masks[i]
            if m == 0:
                return False
            if m & (m - 1) == 0:  # singleton: remove from peers
                notm = full ^ m
                for p in peers[i]:
                    pm = masks[p]
                    if pm & m:
                        pm &= notm
                        if pm == 0:
                            return False
                        masks[p] = pm
                        if not inq[p]:
                            inq[p] = 1
                            queue.append(p)
            lo = (m & -m).bit_length()  # smallest value left
            hi = m.bit_length()  # largest value left
            ge = keep_ge[lo]  # neighbours above i keep values >= lo + 1
            for j in smaller_of[i]:
                jm = masks[j]
                nj = jm & ge
                if nj != jm:
                    if nj == 0:
                        return False
                    masks[j] = nj
                    if not inq[j]:
                        inq[j] = 1
                        queue.append(j)
            le = keep_le[hi]  # neighbours below i keep values <= hi - 1
            for j in larger_of[i]:
                jm = masks[j]
                nj = jm & le
                if nj != jm:
                    if nj == 0:
                        return False
                    masks[j] = nj
                    if not inq[j]:
                        inq[j] = 1
                        queue.append(j)
        # hidden singles: a value that fits in one cell of a row/column
        found = False
        for unit in units:
            seen_once = 0
            seen_more = 0
            for i in unit:
                m = masks[i]
                seen_more |= seen_once & m
                seen_once |= m
            if seen_once != full:
                return False  # some value fits nowhere
            singles = seen_once & ~seen_more
            while singles:
                bit = singles & -singles
                singles ^= bit
                for i in unit:
                    if masks[i] & bit:
                        if masks[i] & (masks[i] - 1) == 0 and masks[i] != bit:
                            return False
                        if masks[i] != bit:
                            masks[i] = bit
                            found = True
                            if not inq[i]:
                                inq[i] = 1
                                queue.append(i)
                        break
        if not found:
            return True


def search(masks, peers, units, ineq, keep_ge, keep_le, full, n):
    best = -1
    best_count = n + 1
    for i, m in enumerate(masks):
        c = m.bit_count()
        if 1 < c < best_count:
            best_count = c
            best = i
            if c == 2:
                break
    if best < 0:
        return masks
    m = masks[best]
    while m:
        bit = m & -m
        m ^= bit
        child = masks[:]
        child[best] = bit
        if propagate(child, [best], peers, units, ineq, keep_ge, keep_le, full, n):
            got = search(child, peers, units, ineq, keep_ge, keep_le, full, n)
            if got is not None:
                return got
    return None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = list(map(int, f.read().split()))
    pos = 1
    out_lines = []
    for _ in range(data[0]):
        n, k = data[pos], data[pos + 1]
        pos += 2
        givens = data[pos:pos + n * n]
        pos += n * n
        smaller_of = [[] for _ in range(n * n)]
        larger_of = [[] for _ in range(n * n)]
        for _ in range(k):
            r1, c1, r2, c2 = data[pos:pos + 4]
            pos += 4
            a, b = r1 * n + c1, r2 * n + c2
            smaller_of[a].append(b)
            larger_of[b].append(a)
        ineq = (smaller_of, larger_of)
        masks = solve(n, givens, ineq)
        vals = [str(m.bit_length()) for m in masks]
        for r in range(n):
            out_lines.append(" ".join(vals[r * n:(r + 1) * n]))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name.rsplit(".", 1)[0] + ".out"), "w") as f:
        f.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
