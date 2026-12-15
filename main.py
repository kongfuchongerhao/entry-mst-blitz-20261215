#!/usr/bin/env python3
"""Fast minimum-spanning-tree solver.

Input (first regular file in $MAKEFUN_INPUT_DIR, default /input):
    n m
    u v w          (m lines, nodes are 0-indexed)

Output ($MAKEFUN_OUTPUT_DIR, default /output, same stem with .out):
    total weight of a minimum spanning tree, or -1 if disconnected.
    A single node (n == 1) yields 0.

Method
------
Kruskal over edges packed into single integer keys.  With k bits per
node id a key is

    key = (w << 2k) | (u << k) | v

so one integer sort orders edges by weight and the endpoints/weight
are recovered with shifts and a mask inside the scan -- no tuples,
no per-edge objects.  A union-find with path halving and union by
size drives the scan, which stops as soon as n-1 edges are taken.

Dense graphs get an exact shortcut, never an approximation: a strided
sample of the weights estimates a cutoff T such that roughly 6n edges
weigh at most T.  Only those edges are sorted and scanned first.  If
they already connect the graph, Kruskal would never look at a heavier
edge, so the tree found is the true MST.  If they do not connect it,
the remaining edges are sorted and the scan continues from the same
union-find state, which is exactly a full Kruskal run split in two.

When numpy is available it parses the input and builds/sorts the
packed keys in vectorised C loops (keys are offset by the minimum
weight so they fit in signed 64 bits; if the weight range is too
wide for that, an argsort fallback is used).  Without numpy the same
packed-key algorithm runs in pure Python.
"""

import os
import sys

try:
    import numpy as np
except Exception:  # pragma: no cover - numpy is optional
    np = None


# ---------------------------------------------------------------- scans

def scan_packed(keys, parent, size, taken, total, k, mask, shift, w_offset):
    """Kruskal-scan sorted packed keys, mutating the union-find.

    Returns (total, taken).  Stops early once the tree is complete.
    """
    need = len(parent) - 1
    for key in keys:
        u = (key >> k) & mask
        v = key & mask
        if u == v:
            continue
        ru = u
        while parent[ru] != ru:
            parent[ru] = parent[parent[ru]]
            ru = parent[ru]
        rv = v
        while parent[rv] != rv:
            parent[rv] = parent[parent[rv]]
            rv = parent[rv]
        if ru == rv:
            continue
        if size[ru] < size[rv]:
            ru, rv = rv, ru
        parent[rv] = ru
        size[ru] += size[rv]
        total += (key >> shift) + w_offset
        taken += 1
        if taken == need:
            break
    return total, taken


def scan_triples(us, vs, ws, parent, size):
    """Kruskal-scan parallel u/v/w sequences already sorted by w."""
    need = len(parent) - 1
    taken = 0
    total = 0
    for u, v, w in zip(us, vs, ws):
        if u == v:
            continue
        ru = u
        while parent[ru] != ru:
            parent[ru] = parent[parent[ru]]
            ru = parent[ru]
        rv = v
        while parent[rv] != rv:
            parent[rv] = parent[parent[rv]]
            rv = parent[rv]
        if ru == rv:
            continue
        if size[ru] < size[rv]:
            ru, rv = rv, ru
        parent[rv] = ru
        size[ru] += size[rv]
        total += w
        taken += 1
        if taken == need:
            break
    return total, taken


def finish(total, taken, n):
    return total if taken == n - 1 else -1


# ------------------------------------------------------------ numpy path

def solve_numpy(a, n, m):
    u = a[2:2 + 3 * m:3]
    v = a[3:2 + 3 * m:3]
    w = a[4:2 + 3 * m:3]
    if m:
        hi = int(max(u.max(), v.max()))
        lo = int(min(u.min(), v.min()))
        if hi >= n or lo < 0:
            if lo >= 1 and hi == n:
                # Unambiguously 1-indexed despite the spec; shift down.
                u = u - 1
                v = v - 1
            else:
                ok = (u >= 0) & (u < n) & (v >= 0) & (v < n)
                u, v, w = u[ok], v[ok], w[ok]
                m = int(w.shape[0])
    if m < n - 1:
        return -1

    parent = list(range(n))
    size = [1] * n
    k = max(1, (n - 1).bit_length())
    shift = 2 * k
    mask = (1 << k) - 1
    w_min = int(w.min())
    w_span = int(w.max()) - w_min

    if w_span.bit_length() + shift > 63:
        # Weight range too wide to pack into int64: argsort instead.
        order = np.argsort(w)
        total, taken = scan_triples(
            u[order].tolist(), v[order].tolist(), w[order].tolist(),
            parent, size)
        return finish(total, taken, n)

    def pack(uu, vv, ww):
        return ((ww - w_min) << shift) | (uu << k) | vv

    # Dense graph: try the sampled-cutoff shortcut first.  The kept
    # set must comfortably exceed the ~0.5*n*ln(n) edges Kruskal
    # typically scans before connecting, so scale the target with
    # n*log(n) instead of a flat multiple of n.
    if m >= 200000 and m > 12 * n:
        target = min(m, int(n * max(6.0, 0.8 * np.log(n) + 2.0)))
        stride = max(1, m // 262144)
        sample = w[::stride]
        pos = int((sample.shape[0] - 1) * target / m)
        cutoff = np.partition(sample, pos)[pos]
        keep = w <= cutoff
        kept = int(np.count_nonzero(keep))
        if n - 1 <= kept < 0.75 * m:
            keys = pack(u[keep], v[keep], w[keep])
            keys.sort()
            total, taken = scan_packed(
                memoryview(keys), parent, size, 0, 0,
                k, mask, shift, w_min)
            if taken == n - 1:
                return total
            rest = ~keep
            keys = pack(u[rest], v[rest], w[rest])
            keys.sort()
            total, taken = scan_packed(
                memoryview(keys), parent, size, taken, total,
                k, mask, shift, w_min)
            return finish(total, taken, n)

    keys = pack(u, v, w)
    keys.sort()
    total, taken = scan_packed(
        memoryview(keys), parent, size, 0, 0, k, mask, shift, w_min)
    return finish(total, taken, n)


# ------------------------------------------------------- pure-python path

def solve_python(ints, n, m):
    us = ints[2:2 + 3 * m:3]
    vs = ints[3:2 + 3 * m:3]
    ws = ints[4:2 + 3 * m:3]
    if m:
        hi = max(max(us), max(vs))
        lo = min(min(us), min(vs))
        if hi >= n or lo < 0:
            if lo >= 1 and hi == n:
                us = [x - 1 for x in us]
                vs = [x - 1 for x in vs]
            else:
                triples = [(a, b, c) for a, b, c in zip(us, vs, ws)
                           if 0 <= a < n and 0 <= b < n]
                us = [t[0] for t in triples]
                vs = [t[1] for t in triples]
                ws = [t[2] for t in triples]
                m = len(ws)
    if m < n - 1:
        return -1

    parent = list(range(n))
    size = [1] * n
    k = max(1, (n - 1).bit_length())
    shift = 2 * k
    mask = (1 << k) - 1
    # Negative weights pack fine: (w << shift) has zero low bits, so
    # OR-ing the endpoints equals adding them, and key >> shift
    # recovers w exactly.
    packed = [(w << shift) | (u << k) | v for u, v, w in zip(us, vs, ws)]
    del us, vs, ws, ints

    if m >= 200000 and m > 12 * n:
        target = 6 * n
        stride = max(1, m // 262144)
        sample = sorted(packed[i] >> shift for i in range(0, m, stride))
        cutoff_w = sample[int((len(sample) - 1) * target / m)]
        bound = (cutoff_w + 1) << shift  # keys < bound  <=>  w <= cutoff
        kept = [key for key in packed if key < bound]
        if n - 1 <= len(kept) < 0.75 * m:
            kept.sort()
            total, taken = scan_packed(
                kept, parent, size, 0, 0, k, mask, shift, 0)
            if taken == n - 1:
                return total
            rest = [key for key in packed if key >= bound]
            rest.sort()
            total, taken = scan_packed(
                rest, parent, size, taken, total, k, mask, shift, 0)
            return finish(total, taken, n)

    packed.sort()
    total, taken = scan_packed(packed, parent, size, 0, 0, k, mask, shift, 0)
    return finish(total, taken, n)


def solve_floats(data):
    """Fallback for non-integer weights: plain sorted-edge Kruskal."""
    vals = list(map(float, data.split()))
    if len(vals) < 2:
        return -1
    n = int(vals[0])
    m = int(vals[1])
    if n <= 1:
        return 0
    m = max(0, min(m, (len(vals) - 2) // 3))
    edges = [(vals[4 + 3 * i], int(vals[2 + 3 * i]), int(vals[3 + 3 * i]))
             for i in range(m)]
    edges.sort()
    parent = list(range(n))
    size = [1] * n
    total, taken = scan_triples(
        [e[1] for e in edges], [e[2] for e in edges],
        [e[0] for e in edges], parent, size)
    return finish(total, taken, n)


# ----------------------------------------------------------------- driver

def solve_bytes(data):
    if not data.split():
        return -1
    if b"." in data or b"e" in data or b"E" in data:
        return solve_floats(data)
    if np is not None:
        a = np.fromstring(data, dtype=np.int64, sep=" ")
        if a.shape[0] < 2:
            return -1
        n = int(a[0])
        if n <= 1:
            return 0
        m = max(0, min(int(a[1]), (a.shape[0] - 2) // 3))
        return solve_numpy(a, n, m)
    ints = list(map(int, data.split()))
    if len(ints) < 2:
        return -1
    n = ints[0]
    if n <= 1:
        return 0
    m = max(0, min(ints[1], (len(ints) - 2) // 3))
    return solve_python(ints, n, m)


def format_result(result):
    if isinstance(result, float):
        if result == int(result):
            return str(int(result))
        return repr(result)
    return str(result)


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(os.listdir(input_dir))
    except OSError:
        return 0
    files = [name for name in names
             if os.path.isfile(os.path.join(input_dir, name))]
    if not files:
        return 0
    name = files[0]
    with open(os.path.join(input_dir, name), "rb") as fh:
        data = fh.read()
    result = solve_bytes(data)
    os.makedirs(output_dir, exist_ok=True)
    stem = name.rsplit(".", 1)[0] if "." in name[1:] else name
    out_name = (stem or name) + ".out"
    with open(os.path.join(output_dir, out_name), "w") as fh:
        fh.write(format_result(result) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
