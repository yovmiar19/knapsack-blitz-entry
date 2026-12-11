"""Exact 0/1 knapsack batch solver (make.fun knapsack-blitz).

Reads the single batch file in /input, writes one exact optimum per case to
/output. Every case meets at least one published bound (n*W <= 2e6,
n*totalValue <= 2e6, n <= 30, or everything fits), so the solver dispatches
per case between: sum-when-all-fit, weight-grouped capacity DP, value DP,
meet-in-the-middle, and a Pareto-frontier DP that aborts to a predictable
method if the frontier explodes (strongly correlated weights/values).
"""

import os
from bisect import bisect_right

IN_DIR = "/input"
OUT_DIR = "/output"
INF = 1 << 62


def cap_dp(items, W):
    """DP over capacity; items sorted by weight, width grows with prefix weight."""
    items.sort()
    dp = [0] * (W + 1)
    cur = 0
    for w, v in items:
        cur += w
        hi = cur if cur < W else W
        dp[w:hi + 1] = [a if a >= (b := x + v) else b
                        for a, x in zip(dp[w:hi + 1], dp[:hi + 1 - w])]
    return max(dp)


def grouped_cap_dp(items, W):
    """Many items, small W: per weight keep only the floor(W/w) best values
    (no feasible set holds more items of that weight), then capacity DP."""
    groups = [[] for _ in range(W + 1)]
    for w, v in items:
        groups[w].append(v)
    dp = [0] * (W + 1)
    cur = 0
    for w in range(1, W + 1):
        vs = groups[w]
        if not vs:
            continue
        k = W // w
        if len(vs) > k:
            vs = sorted(vs, reverse=True)[:k]
        for v in vs:
            cur += w
            hi = cur if cur < W else W
            dp[w:hi + 1] = [a if a >= (b := x + v) else b
                            for a, x in zip(dp[w:hi + 1], dp[:hi + 1 - w])]
    return max(dp)


def value_dp(items, W, total_value):
    """DP over value: dp[x] = lightest weight achieving value x exactly."""
    pairs = sorted((v, w) for w, v in items)
    dp = [INF] * (total_value + 1)
    dp[0] = 0
    cur = 0
    for v, w in pairs:
        cur += v
        hi = cur if cur < total_value else total_value
        dp[v:hi + 1] = [a if a <= (b := x + w) else b
                        for a, x in zip(dp[v:hi + 1], dp[:hi + 1 - v])]
    best = 0
    for val, wt in enumerate(dp):
        if wt <= W:
            best = val
    return best


def mitm(items, W, total_value):
    """Meet in the middle; subsets encoded as single ints (weight << shift | value)."""
    shift = total_value.bit_length()
    mask = (1 << shift) - 1
    lim = (W << shift) | mask
    h = len(items) // 2

    rk = [0]
    for w, v in items[h:]:
        k = (w << shift) | v
        rk += [y for x in rk if (y := x + k) <= lim]
    rk.sort()
    fw = []
    fv = []
    best = -1
    for x in rk:
        v = x & mask
        if v > best:
            best = v
            fw.append(x >> shift)
            fv.append(v)
    lk = [0]
    for w, v in items[:h]:
        k = (w << shift) | v
        lk += [y for x in lk if (y := x + k) <= lim]
    ans = 0
    for x in lk:
        i = bisect_right(fw, W - (x >> shift)) - 1
        t = (x & mask) + fv[i]
        if t > ans:
            ans = t
    return ans


def frontier(items, W, total_value, alt_cost):
    """Pareto-frontier DP over encoded (weight, value) states.

    Returns the optimum, or None if the frontier grows so fast that the
    alternative method (whose estimated cost is alt_cost ns) is safer:
    more than half of all subsets surviving the prune means weights and
    values are strongly correlated and the frontier will keep exploding.
    """
    shift = total_value.bit_length()
    mask = (1 << shift) - 1
    lim = (W << shift) | mask
    states = [0]
    n = len(items)
    sat = W * 35 // 100
    if sat < 256:
        sat = 256
    for i, (w, v) in enumerate(items, 1):
        k = (w << shift) | v
        states += [y for x in states if (y := x + k) <= lim]
        states.sort()
        out = []
        best = -1
        for x in states:
            vv = x & mask
            if vv > best:
                best = vv
                out.append(x)
        states = out
        f = len(states)
        if 12 <= i <= 40 and f > (1 << (i - 1)) and alt_cost <= 100_000_000:
            return None
        if f > sat and (n - i) * 2 * f * 150 > alt_cost:
            return None
    return states[-1] & mask


def solve_case(ws, vs, W):
    """ws/vs: parallel weight/value lists for one case; W: capacity."""
    if ws and max(ws) <= W:
        if sum(ws) <= W:
            return sum(vs)
        usable = [(w, v) for w, v in zip(ws, vs) if v > 0]
        tv = sum(vs)  # every item usable; v == 0 items add nothing
    else:
        usable = [(w, v) for w, v in zip(ws, vs) if w <= W and v > 0]
        if not usable:
            return 0
        if sum(w for w, _ in usable) <= W:
            return sum(v for _, v in usable)
        tv = sum(v for _, v in usable)
    if not usable:
        return 0
    n = len(usable)

    if n > 8 * W and W <= 100000:
        return grouped_cap_dp(usable, W)

    cap_cost = n * W * 50          # estimated ns, dense capacity DP
    val_cost = n * tv * 40         # estimated ns, dense value DP
    if val_cost <= cap_cost:
        if n <= 30 and (1 << (n // 2 + 1)) * 370 < val_cost // 2:
            return mitm(usable, W, tv)
        return value_dp(usable, W, tv)

    if n <= 16:
        if cap_cost < 20000:
            return cap_dp(usable, W)
        return mitm(usable, W, tv)
    if cap_cost <= n * 11520:
        return cap_dp(usable, W)
    alt_cost = (1 << (n // 2 + 1)) * 370 if n <= 30 else cap_cost
    ans = frontier(usable, W, tv, alt_cost)
    if ans is not None:
        return ans
    if n <= 30:
        return mitm(usable, W, tv)
    return cap_dp(usable, W)


def main():
    name = os.listdir(IN_DIR)[0]
    with open(os.path.join(IN_DIR, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    pos = 1
    for _ in range(nums[0]):
        n = nums[pos]
        W = nums[pos + 1]
        pos += 2
        ws = nums[pos:pos + 2 * n:2]
        vs = nums[pos + 1:pos + 2 * n:2]
        pos += 2 * n
        answers.append(str(solve_case(ws, vs, W)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
