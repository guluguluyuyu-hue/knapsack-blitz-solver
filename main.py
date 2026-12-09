"""Exact 0/1 knapsack solver (Python 3.13, standard library only).

Reads the only file in /input (<id>.in): T cases, each "N W" followed by
N lines "weight value". Writes /output/<id>.out with one line per case:
the maximum total value whose total weight is at most W.

Every case meets at least one of the bounty's bounds (n = usable items):
n*W <= 2e6, n*total_value <= 2e6, n <= 30, or all usable items fit.
The solver picks a method per case by estimated cost:

- all usable items fit        -> sum of values
- many items, small capacity  -> keep only the best floor(W/w) values
                                 per weight w (more can never be taken)
- Pareto frontier of (weight, value) pairs no other pair beats, tried
  first when it plausibly beats the alternatives, with a size cap that
  falls back to the cheapest guaranteed method if it grows too large
- DP over capacities          -> O(n*W)
- DP over values              -> O(n*total_value); when items share few
                                 distinct values, a grouped transition
                                 (divide and conquer on a monotone argmin)
- meet in the middle          -> O(2^(n/2)) for small n
"""

import os
from bisect import bisect_right
from heapq import nlargest


def frontier(items, capacity, cap):
    """Pareto frontier method. Items must be sorted by weight descending
    (large items first keeps the shifted frontier short). Returns the
    optimum, or None if the frontier grows past `cap` pairs."""
    fw = [0]  # frontier weights, strictly increasing
    fv = [0]  # frontier values, strictly increasing
    last = len(items) - 1
    for index, (w, v) in enumerate(items):
        # Shifted frontier: taking this item on top of each pair that fits.
        k = bisect_right(fw, capacity - w)
        sw = [x + w for x in fw[:k]]
        sv = [x + v for x in fv[:k]]
        # Merge the two weight-sorted lists, dropping dominated pairs
        # (a pair is dominated when an earlier, lighter pair is worth
        # at least as much).
        nw = []
        nv = []
        na = nw.append
        nb = nv.append
        i = j = 0
        n = len(fw)
        best = -1
        while i < n and j < k:
            wi = fw[i]
            wj = sw[j]
            if wi < wj:
                cv = fv[i]
                i += 1
                if cv > best:
                    na(wi)
                    nb(cv)
                    best = cv
            elif wj < wi:
                cv = sv[j]
                j += 1
                if cv > best:
                    na(wj)
                    nb(cv)
                    best = cv
            else:
                a = fv[i]
                b = sv[j]
                cv = a if a >= b else b
                i += 1
                j += 1
                if cv > best:
                    na(wi)
                    nb(cv)
                    best = cv
        # Tails: values strictly increase, so bisect past dominated pairs
        # and extend with the rest in bulk.
        if i < n:
            i2 = bisect_right(fv, best, i, n)
            if i2 < n:
                nw.extend(fw[i2:])
                nv.extend(fv[i2:])
        if j < k:
            j2 = bisect_right(sv, best, j, k)
            if j2 < k:
                nw.extend(sw[j2:])
                nv.extend(sv[j2:])
        fw = nw
        fv = nv
        if len(fw) > cap and index < last:
            return None
    return fv[-1]


def dp_capacity(items, capacity):
    """DP over capacities: dp[c] = best value with weight at most c.
    Items sorted by weight ascending so the reachable range grows slowly.
    The list comprehension is fully built before the slice assignment,
    so each item is used at most once."""
    dp = [0] * (capacity + 1)
    hi = 0
    for w, v in items:
        hi += w
        if hi > capacity:
            hi = capacity
        dp[w:hi + 1] = [x if x >= y + v else y + v
                        for x, y in zip(dp[w:hi + 1], dp)]
    return max(dp)


def dp_value(items, capacity, total_value):
    """DP over values: dp[x] = lightest weight achieving value x
    (capped at capacity + 1), then the largest x with dp[x] <= capacity.
    With few distinct values shared by many items, use the grouped
    transition instead."""
    groups = {}
    for w, v in items:
        if v in groups:
            groups[v].append(w)
        else:
            groups[v] = [w]
    if len(groups) <= 8 and len(items) >= 20 * len(groups):
        return dp_value_grouped(groups, capacity, total_value)
    inf = capacity + 1
    dp = [inf] * (total_value + 1)
    dp[0] = 0
    hi = 0
    for w, v in sorted(items):
        hi += v
        dp[v:hi + 1] = [x if x <= y + w else y + w
                        for x, y in zip(dp[v:hi + 1], dp)]
    for value in range(total_value, -1, -1):
        if dp[value] <= capacity:
            return value
    return 0


def dp_value_grouped(groups, capacity, total_value):
    """DP over values, one distinct value at a time. Taking t items of
    value `val` costs at least P[t], the sum of the t lightest weights
    in the group, so the transition is ndp[x] = min_t dp[x - t*val] + P[t].
    P is convex (its differences are the sorted weights), which makes
    the argmin monotone in x, so each residue class modulo val is
    evaluated by divide and conquer instead of scanning every t.
    The sentinel must stay uncapped (far above any real total weight)
    or that monotonicity breaks."""
    inf = 10 ** 30
    dp = [inf] * (total_value + 1)
    dp[0] = 0
    hi = 0  # largest value reachable before this group
    for val, weights in groups.items():
        weights.sort()
        prefix = [0]
        for w in weights:
            prefix.append(prefix[-1] + w)
        count = len(weights)
        nhi = hi + val * count
        ndp = [inf] * (total_value + 1)
        for r in range(val):
            kmax = (nhi - r) // val
            if kmax < 0:
                continue
            # a[j] = dp[r + j*val]; ndp[r + k*val] = min_j a[j] + P[k-j]
            a = dp[r:hi + 1:val]
            jcap = len(a) - 1
            stack = [(0, kmax, 0, min(kmax, jcap))]
            while stack:
                klo, khi, jlo, jhi = stack.pop()
                if klo > khi:
                    continue
                km = (klo + khi) // 2
                lo = jlo if jlo > km - count else km - count
                if lo < 0:
                    lo = 0
                hi_j = jhi if jhi < km else km
                if hi_j > jcap:
                    hi_j = jcap
                best = inf
                bj = lo
                for j in range(lo, hi_j + 1):
                    cand = a[j] + prefix[km - j]
                    if cand < best:
                        best = cand
                        bj = j
                ndp[r + km * val] = best
                stack.append((klo, km - 1, jlo, bj))
                stack.append((km + 1, khi, bj, jhi))
        dp = ndp
        hi = nhi
    for value in range(total_value, -1, -1):
        if dp[value] <= capacity:
            return value
    return 0


def meet_in_middle(items, capacity):
    """Enumerate both halves, prune the right half to its Pareto
    frontier, then pair each left subset with the best right subset
    that still fits (bisect on weight, so an exact fill counts)."""
    half = len(items) // 2

    def subsets(part):
        subs = [(0, 0)]
        for w, v in part:
            subs += [(t, y + v) for x, y in subs if (t := x + w) <= capacity]
        return subs

    left = subsets(items[:half])
    right = subsets(items[half:])
    right.sort()
    rw = []
    rv = []
    best = -1
    for w, v in right:
        if v > best:
            if rw and rw[-1] == w:
                rv[-1] = v
            else:
                rw.append(w)
                rv.append(v)
            best = v
    return max(v + rv[bisect_right(rw, capacity - w) - 1] for w, v in left)


def prune_by_weight(items, capacity):
    """At most floor(capacity / w) items of weight w can be taken, so
    only that many highest values per weight can matter."""
    buckets = [[] for _ in range(capacity + 1)]
    for w, v in items:
        buckets[w].append(v)
    kept = []
    for w in range(1, capacity + 1):
        values = buckets[w]
        if not values:
            continue
        limit = capacity // w
        if len(values) > limit:
            values = nlargest(limit, values)
        kept.extend((w, v) for v in values)
    return kept


def solve_case(items, capacity):
    """Exact optimum for one case. `items` holds only usable items
    (weight <= capacity, value > 0)."""
    if capacity == 0 or not items:
        return 0
    weights, values = zip(*items)
    total_weight = sum(weights)
    total_value = sum(values)
    if total_weight <= capacity:
        return total_value
    n = len(items)
    if n > 6 * capacity:
        items = prune_by_weight(items, capacity)
        weights, values = zip(*items)
        total_weight = sum(weights)
        total_value = sum(values)
        if total_weight <= capacity:
            return total_value
        n = len(items)

    # Estimated costs of the guaranteed methods, in rough units of
    # inner-loop elements.
    cap_cost = n * capacity
    val_cost = n * total_value
    mitm_cost = 16 << ((n + 1) // 2) if n <= 32 else None
    kind = "capacity"
    best_cost = cap_cost
    if val_cost < best_cost:
        kind = "value"
        best_cost = val_cost
    if mitm_cost is not None and mitm_cost < best_cost:
        kind = "mitm"
        best_cost = mitm_cost

    if kind == "mitm" and n <= 16:
        return meet_in_middle(items, capacity)

    # Try the Pareto frontier first when it plausibly wins. Its merge
    # step costs a few DP elements per frontier pair; when items are
    # heavy relative to the capacity the shifted frontier is truncated
    # short, so the factor is smaller. The cap bounds the wasted work
    # before falling back to the cheapest guaranteed method.
    factor = 3 if 20 * total_weight >= n * capacity else 8
    cap = best_cost // (factor * n)
    if kind == "mitm" and cap > 1024:
        cap = 1024
    if cap > 65536:  # safety bound; in-bound cases never reach it
        cap = 65536
    if cap >= 24:
        result = frontier(sorted(items, reverse=True), capacity, cap)
        if result is not None:
            return result

    if kind == "capacity":
        return dp_capacity(sorted(items), capacity)
    if kind == "value":
        return dp_value(items, capacity, total_value)
    return meet_in_middle(items, capacity)


def main(input_dir="/input", output_dir="/output"):
    name = next(f for f in os.listdir(input_dir) if f.endswith(".in"))
    with open(os.path.join(input_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    if nums:
        pos = 1
        for _ in range(nums[0]):
            count = nums[pos]
            capacity = nums[pos + 1]
            pos += 2
            end = pos + 2 * count
            if count == 0 or capacity == 0:
                answers.append("0")
            elif capacity > 100000 and sum(nums[pos:end:2]) <= capacity:
                # Everything fits (zero-value items included): the
                # answer is the total value, no filtering needed.
                answers.append(str(sum(nums[pos + 1:end:2])))
            else:
                items = [(w, v) for w, v in zip(nums[pos:end:2],
                                                 nums[pos + 1:end:2])
                         if w <= capacity and v > 0]
                answers.append(str(solve_case(items, capacity)))
            pos = end
    os.makedirs(output_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(output_dir, out_name), "w") as fh:
        if answers:
            fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
