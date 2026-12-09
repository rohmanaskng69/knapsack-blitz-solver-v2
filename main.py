#!/usr/bin/env python3
"""Knapsack Blitz v2 -- adaptive exact 0/1 knapsack solver.

Reads one batch of cases from /input/<id>.in (the only file in /input) and
writes one answer line per case to /output/<id>.out.  When /input holds no
.in file (local runs), it reads stdin and writes stdout instead.

Design (all exact, all deterministic; per case the cheapest method wins):
  * all usable items fit -> their total value (C-level slice sums, no
    per-item Python loop when the case is large).
  * meet in the middle for very small n (<= 12, calibrated fastest there).
  * top-k per weight group (bucketed, nlargest) collapses huge-N/small-W.
  * Lagrangian dual + window search for few distinct values (tiny values):
    an exact rational dual bound certifies the optimum, else DP over values.
  * branch and bound (ratio order, greedy incumbent, fractional-knapsack
    upper bound from prefix sums + bisect, exact integer arithmetic) for
    the mid/large regimes; node-capped with an exact fallback.
  * meet in the middle (n <= 40) and a Pareto frontier as exact fallbacks.
Standard library only; no network; deterministic output.
"""

import heapq
import os
from bisect import bisect_right
from fractions import Fraction
from itertools import product as _product

INF = 1 << 62
NODE_CAP = 60000
DP_CELLS = 500  # DP over capacities is primary only when this cheap


def dp_weight(items, W):
    """Max value with capacity W; items are (weight, value), all usable."""
    dp = [0] * (W + 1)
    for w, v in items:
        # RHS is built whole from the old dp before assignment, so each
        # item is used at most once.  A list comprehension is the fastest
        # per-cell loop CPython offers here (map/max was measured ~2.5x
        # slower; a plain reversed loop ~3x slower).
        dp[w:] = [a if a >= b + v else b + v for a, b in zip(dp[w:], dp)]
    return dp[W]


def dp_value(items, total_value, W):
    """Max value; dp[v] = least weight reaching exactly value v.

    Items are processed in ascending value order: the shrinking slice
    then covers sum(cur) cells instead of ~n*V/2, which is strictly less
    work.  Order does not affect correctness (each item used once).
    """
    dp = [INF] * (total_value + 1)
    dp[0] = 0
    cur = 0  # total value of items processed so far; dp beyond cur is INF
    for w, v in sorted(items, key=lambda p: p[1]):
        # Only values up to cur + v can change (cur + 1 entries: values
        # v .. cur + v inclusive).
        seg = dp[v:cur + v + 1]
        dp[v:cur + v + 1] = [a if a <= b + w else b + w for a, b in zip(seg, dp)]
        cur += v
    best = 0
    for v, d in enumerate(dp):
        if d <= W:
            best = v
    return best


def _subsets(part, W):
    """All (weight, value) pairs of a part's subsets that fit in W."""
    subs = [(0, 0)]
    for w, v in part:
        subs += [(sw + w, sv + v) for sw, sv in subs if sw + w <= W]
    return subs


def meet_in_middle(items, W):
    """Exact meet in the middle; n is small (<= ~40) when called."""
    half = len(items) // 2
    right = _subsets(items[half:], W)
    right.sort()
    # Pareto frontier of the right half: strictly increasing weights with
    # strictly increasing best values; a heavier pair that is worth no
    # more than a lighter one can never be part of an optimum.
    rw = []
    rv = []
    best = -1
    for w, v in right:
        if v > best:
            best = v
            rw.append(w)
            rv.append(v)
    ans = 0
    br = bisect_right
    for w, v in _subsets(items[:half], W):
        j = br(rw, W - w) - 1
        if j >= 0:
            tot = v + rv[j]
            if tot > ans:
                ans = tot
    return ans


def pareto_dp(items, W):
    """Fallback exact method: Pareto frontier of (weight, value) pairs.

    Used only when a case meets none of the cheap bounds (the brief
    guarantees that never happens); it never allocates a W-sized array.
    """
    frontier = [(0, 0)]
    for w, v in items:
        cand = [(fw + w, fv + v) for fw, fv in frontier if fw <= W - w]
        if not cand:
            continue
        merged = sorted(frontier + cand)
        pruned = []
        best = -1
        for fw, fv in merged:
            if fv > best:
                best = fv
                pruned.append((fw, fv))
        frontier = pruned
    return frontier[-1][1] if frontier else 0


def branch_and_bound(items, W, node_cap=NODE_CAP):
    """Exact branch and bound.  Returns (value, nodes, capped).

    Items are ordered by value/weight ratio.  The upper bound at a node
    is the fractional-knapsack fill of the remaining capacity, computed
    from prefix sums with a bisect -- O(log n) per node, all integer
    arithmetic (the fractional piece is rounded UP, so the bound stays
    valid).  The incumbent starts at the ratio-greedy solution.
    """
    order = sorted(items, key=lambda p: (-p[1] / p[0], p[0]))
    n = len(order)
    ws = [w for w, _ in order]
    vs = [v for _, v in order]
    prefW = [0] * (n + 1)
    prefV = [0] * (n + 1)
    for i in range(n):
        prefW[i + 1] = prefW[i] + ws[i]
        prefV[i + 1] = prefV[i] + vs[i]
    total_w = prefW[n]
    total_v = prefV[n]
    best = 0
    rem = W
    fits = 0
    for w, v in order:
        if w <= rem:
            rem -= w
            best += v
            fits += 1
    # Risky regime: many items fit AND values are tiny.  Then near-ties
    # abound and the tree explodes even though the fractional gap is
    # small; the caller falls back to DP over values instead.
    if fits >= 40 and total_v <= 50 * n:
        return None, 0, True
    nodes = 0
    stack = [(0, W, 0)]
    while stack:
        idx, rem, cur = stack.pop()
        nodes += 1
        if nodes > node_cap:
            return None, nodes, True
        if idx >= n or rem == 0:
            if cur > best:
                best = cur
            continue
        if total_w - prefW[idx] <= rem:
            # Everything left fits: take it all, this subtree is done.
            tot = cur + (total_v - prefV[idx])
            if tot > best:
                best = tot
            continue
        # Largest k with prefW[k] - prefW[idx] <= rem; item k is fractional.
        k = bisect_right(prefW, prefW[idx] + rem, idx + 1, n + 1) - 1
        bound = cur + (prefV[k] - prefV[idx])
        if k < n:
            rw = rem - (prefW[k] - prefW[idx])
            wk, vk = ws[k], vs[k]
            bound += (rw * vk + wk - 1) // wk  # ceil: keeps bound valid
        if bound <= best:
            continue
        w0, v0 = ws[idx], vs[idx]
        stack.append((idx + 1, rem, cur))
        if w0 <= rem:
            stack.append((idx + 1, rem - w0, cur + v0))
    return best, nodes, False


def lagrangian(items, W, window=5):
    """Exact optimum for few distinct values via a Lagrangian dual.

    Group items by value a; in group a the t lightest items are always
    the best t (prefix sums pref_a).  The problem becomes choosing counts
    t_a to maximise sum a*t_a with sum pref_a[t_a] <= W.  For any
    lam >= 0, D(lam) = lam*W + sum_a max_t (a*t - lam*pref_a[t]) is a
    valid upper bound; with lam from a bisection it is nearly tight, and
    it is evaluated in exact rational arithmetic.  A window search around
    the Lagrangian counts then either reaches floor(D) -- certified
    optimal -- or reports uncertified and the caller falls back to DP.
    Returns (value_or_None, certified).
    """
    groups = {}
    for w, v in items:
        g = groups.get(v)
        if g is None:
            groups[v] = [w]
        else:
            g.append(w)
    if len(groups) > 5:
        return None, False
    prefs = {}
    diffs = {}
    for a, ws in groups.items():
        ws.sort()
        pref = [0]
        s = 0
        for w in ws:
            s += w
            pref.append(s)
        prefs[a] = pref
        diffs[a] = [pref[i + 1] - pref[i] for i in range(len(ws))]
    avals = sorted(prefs)
    min_diff = min(d[0] for d in diffs.values())

    def t_star(a, lam):
        d = diffs[a]
        if lam <= 0:
            return len(d)
        thr = a / lam
        lo, hi = 0, len(d)
        while lo < hi:
            m = (lo + hi + 1) // 2
            if d[m - 1] <= thr:
                lo = m
            else:
                hi = m - 1
        return lo

    def weight_at(lam):
        return sum(prefs[a][t_star(a, lam)] for a in avals)

    lo, hi = 0.0, avals[-1] / min_diff * 2.0 + 1e-30
    for _ in range(45):
        mid = (lo + hi) / 2
        if weight_at(mid) > W:
            lo = mid
        else:
            hi = mid
    # Exact rational lam (no limit_denominator: lam ~ 1e-11 would round
    # to 0).  Any lam >= 0 gives a valid dual bound.
    fr = Fraction(hi)
    A, B = fr.numerator, fr.denominator
    t_exact = {}
    dual_num = A * W  # dual bound = dual_num / B
    for a in avals:
        d = diffs[a]
        pref = prefs[a]
        # Largest t whose t-th step still gains: a*B >= A*d[t-1].
        lo, hi2 = 0, len(d)
        while lo < hi2:
            m = (lo + hi2 + 1) // 2
            if a * B >= A * d[m - 1]:
                lo = m
            else:
                hi2 = m - 1
        t = lo
        t_exact[a] = t
        dual_num += a * t * B - A * pref[t]
    dual_floor = dual_num // B
    ranges = []
    for a in avals:
        t0 = t_exact[a]
        kmax = len(prefs[a]) - 1
        ranges.append(range(max(0, t0 - window), min(kmax, t0 + window) + 1))
    best_val = -1
    last = avals[-1]
    pref_last = prefs[last]
    for combo in _product(*ranges[:-1]):
        wsum = 0
        vsum = 0
        for a, t in zip(avals[:-1], combo):
            wsum += prefs[a][t]
            vsum += a * t
        if wsum > W:
            continue
        rem = W - wsum
        lo, hi2 = 0, len(pref_last) - 1
        while lo < hi2:
            m = (lo + hi2 + 1) // 2
            if pref_last[m] <= rem:
                lo = m
            else:
                hi2 = m - 1
        tot = vsum + last * lo
        if tot > best_val:
            best_val = tot
    return best_val, best_val >= dual_floor


def group_topk(items, W):
    """Keep, per weight w, only the W//w most valuable items.

    At most W//w items of weight w can ever fit, and swapping a used
    item for a higher-valued one of the same weight never hurts, so the
    rest can never belong to an optimum.  Returns (kept, n, sum_w, sum_v).
    """
    buckets = [[] for _ in range(W + 1)]
    for w, v in items:
        buckets[w].append(v)
    kept = []
    sum_w = 0
    sum_v = 0
    for w in range(1, W + 1):
        vs = buckets[w]
        if not vs:
            continue
        k = W // w
        if len(vs) > k:
            if k == 1:
                vs = [max(vs)]
            else:
                vs = heapq.nlargest(k, vs)
        for v in vs:
            kept.append((w, v))
            sum_w += w
            sum_v += v
    return kept, len(kept), sum_w, sum_v


def solve_case(items, W, sum_w, sum_v):
    """items: usable (weight <= W, value > 0) pairs; sum_w/sum_v their sums."""
    n = len(items)
    if n == 0:
        return 0
    if sum_w <= W:
        return sum_v
    # Top-k per weight group collapses huge-N / small-W cases; only
    # worth it when W is small enough to bucket and n is large.
    if n >= 500 and W <= 100000:
        items, n, sum_w, sum_v = group_topk(items, W)
        if n == 0:
            return 0
        if sum_w <= W:
            return sum_v
    cost_w = n * W
    cost_v = n * sum_v
    # Meet in the middle wins only for very small n (calibrated: at n=12
    # it beats DP and B&B in every W regime; at n>=14 B&B is faster).
    # cost_m estimates MITM in cell units: 5 per subset (calibrated on
    # the n=6..12 grid; the plain v1 factor 6 was measured 0.2ms slower
    # on the 1500-case suite, factor 4 was 1ms slower).
    if n <= 12:
        cost_m = (1 << ((n + 1) // 2)) * 5
        if cost_m <= cost_w and cost_m <= cost_v:
            return meet_in_middle(items, W)
    if cost_w <= DP_CELLS:
        return dp_weight(items, W)
    # Few distinct values + expensive DP over values: the Lagrangian dual
    # usually certifies the optimum in milliseconds; else DP over values.
    # (No dominance filter anywhere: in 0/1 knapsack a "dominated" item
    # can still belong to the optimum together with its dominator.)
    vals = set(v for _, v in items)
    if len(vals) <= 5 and 100000 <= cost_v <= 2000000:
        val, certified = lagrangian(items, W)
        if certified:
            return val
        return dp_value(items, sum_v, W)
    val, _nodes, capped = branch_and_bound(items, W)
    if not capped:
        return val
    # Node cap hit (or the risky tiny-value regime): fall back to the
    # cheapest exact method the case's bound affords.
    if cost_w <= 3000000:
        return dp_weight(items, W)
    if cost_v <= 3000000:
        return dp_value(items, sum_v, W)
    if n <= 40:
        return meet_in_middle(items, W)
    return pareto_dp(items, W)


def solve_bytes(data):
    """data: raw input bytes -> output string (one answer line per case)."""
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    p = 1
    out = []
    for _ in range(t):
        n_in, W = nums[p], nums[p + 1]
        p += 2
        if n_in == 0:
            out.append("0")
            continue
        if n_in >= 100:
            # C-level slice sums: if every item's weight fits in total,
            # every item is usable and the answer is the total value.
            if sum(nums[p:p + 2 * n_in:2]) <= W:
                out.append(str(sum(nums[p + 1:p + 2 * n_in:2])))
                p += 2 * n_in
                continue
        items = []
        sum_w = 0
        sum_v = 0
        for _ in range(n_in):
            w = nums[p]
            v = nums[p + 1]
            p += 2
            if w <= W and v:
                items.append((w, v))
                sum_w += w
                sum_v += v
        out.append(str(solve_case(items, W, sum_w, sum_v)))
    return "\n".join(out) + "\n"


def main():
    in_dir = "/input"
    out_dir = "/output"
    in_path = None
    if os.path.isdir(in_dir):
        for name in sorted(os.listdir(in_dir)):
            if name.endswith(".in"):
                in_path = os.path.join(in_dir, name)
                break
    if in_path is not None:
        with open(in_path, "rb") as f:
            data = f.read()
        result = solve_bytes(data)
        stem = os.path.basename(in_path)[:-3]
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, stem + ".out"), "w") as f:
            f.write(result)
    else:
        import sys
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve_bytes(data))


if __name__ == "__main__":
    main()
