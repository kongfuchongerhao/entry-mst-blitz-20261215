import os


def kruskal(keys, n):
    parent = list(range(n))
    size = [1] * n
    total = 0
    taken = 0
    need = n - 1
    p = parent
    s = size
    for k in keys:
        u = (k >> 16) & 65535
        v = k & 65535
        ru = u
        while p[ru] != ru:
            p[ru] = p[p[ru]]
            ru = p[ru]
        rv = v
        while p[rv] != rv:
            p[rv] = p[p[rv]]
            rv = p[rv]
        if ru != rv:
            if s[ru] < s[rv]:
                ru, rv = rv, ru
            p[rv] = ru
            s[ru] += s[rv]
            total += k >> 32
            taken += 1
            if taken == need:
                return total
    return -1


def solve(data):
    it = map(int, data.split())
    n = next(it)
    m = next(it)
    if n == 1:
        return 0
    if m < n - 1:
        return -1
    if m > 8 * n:
        a = list(it)
        ws = a[2::3]
        sample = sorted(ws[::max(1, m // 2000)])
        frac = min(0.9, 2.5 * n / m)
        cut = sample[min(len(sample) - 1, int(frac * len(sample)))]
        keys = sorted(
            (w << 32) | (u << 16) | v
            for u, v, w in zip(a[0::3], a[1::3], ws)
            if w <= cut
        )
        r = kruskal(keys, n)
        if r >= 0:
            return r
        keys = sorted(
            (w << 32) | (u << 16) | v for u, v, w in zip(a[0::3], a[1::3], ws)
        )
        return kruskal(keys, n)
    keys = sorted((w << 32) | (u << 16) | v for u, v, w in zip(it, it, it))
    return kruskal(keys, n)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    ans = solve(data)
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write(str(ans) + "\n")


if __name__ == "__main__":
    main()
