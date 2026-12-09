# 0/1 Knapsack Blitz — exact solver v2 (Python 3.13, stdlib only).
#
# Reads the batch from /input/<id>.in, writes one answer per case to
# /output/<id>.out.  stdin is closed and stdout is not read, so all I/O
# is through those files.  Local use: python3 main.py <in> <out>.
#
# Every case meets at least one of four bounds (competition rules), so
# per case we pick the cheapest exact method.  The pipeline is:
#
#   1. drop unusable items (weight > W) and zero-value items; a
#      zero-weight item with positive value is always taken (free value);
#   2. all usable items fit -> their total value;
#   3. core reduction: sort by value density, take the greedy lower
#      bound and the fractional (LP) upper bound, then fix every item
#      whose in/out status is forced by those bounds (exact integer
#      arithmetic throughout, so a fixing can never change the optimum);
#      what is left is a small "core" around the break item;
#   4. solve the core with the cheapest exact engine: list DP over
#      capacity, list DP over value, SWAR packed-big-int DP over
#      capacity/value (many DP cells per big-int operation), meet in
#      the middle with Pareto pruning, or a Pareto-frontier DP as a
#      last resort for cases outside the stated bounds.
#
# Nothing here deletes an item merely because another item "dominates"
# it: that rule is valid for unbounded knapsack but false for 0/1 (two
# items can both belong to the optimum even when one dominates the
# other, e.g. (5,1) and (10,1) with W=15).  Item fixings come only
# from the LP-bound tests, which are proven sound in the comments.
import os
import sys
from bisect import bisect_right
from itertools import accumulate

# ------------------------------------------------------------------
# List DPs (slice-assignment comprehensions: per-cell work at C speed)
# ------------------------------------------------------------------

def dp_capacity(items, W):
    # dp[c] = best value with capacity exactly c (monotone, so dp[W]
    # is the best value with capacity at most W).
    dp = [0] * (W + 1)
    for w, v in items:
        dp[w:] = [a if a >= b + v else b + v for a, b in zip(dp[w:], dp)]
    return dp[W]


def dp_value(items, W, total_v):
    # dp[x] = min weight achieving value exactly x.
    INF = 1 << 62
    dp = [INF] * (total_v + 1)
    dp[0] = 0
    for w, v in items:
        dp[v:] = [a if a <= b + w else b + w for a, b in zip(dp[v:], dp)]
    for x in range(total_v, -1, -1):
        if dp[x] <= W:
            return x
    return 0


# ------------------------------------------------------------------
# SWAR packed DPs.
#
# A whole DP table is one Python int: lane c occupies B consecutive
# bits and holds the table entry for c.  Lane values always stay
# below 2**(B-2), which leaves the top two bits of every lane free:
# with that headroom a lane-wise max/min needs no cross-lane borrow,
# so one big-int operation updates every lane at once.
#
# Lane-wise max of packed a, b (values < 2**(B-2)):
#   H has the top bit of every lane set.
#   d = (a ^ H) - b has its top bit set exactly in lanes where a >= b
#   (no borrow can occur: a_c + 2**(B-1) - b_c stays in
#   (2**(B-1) - 2**(B-2), 2**(B-1) + 2**(B-2))).
#   T = d & H;  M = T - (T >> (B-1)) has its low B-1 bits set exactly
#   in lanes where a >= b (again borrow-free, lane by lane).
#   max(a, b) = (a & M) | (b & (ALL ^ M)).
# ------------------------------------------------------------------

def _swar_setup(nlanes, B):
    lane_mask = (1 << B) - 1
    all_bits = (1 << (nlanes * B)) - 1
    rep = all_bits // lane_mask  # 1 in every lane
    top = rep << (B - 1)         # top bit of every lane
    return lane_mask, all_bits, rep, top


def swar_capacity(items, W, total_v):
    # Lane values are feasible packing values, hence <= total_v, so
    # B = total_v.bit_length() + 2 keeps every lane < 2**(B-2).
    B = total_v.bit_length() + 2
    nlanes = W + 1
    lane_mask, all_bits, rep, top = _swar_setup(nlanes, B)
    dp = 0
    for w, v in items:
        # Lanes below w must stay out of the candidate: the item does
        # not fit in those capacities, so clear them (otherwise v*rep
        # would credit its value there).
        low = (1 << (w * B)) - 1
        cand = ((dp << (w * B)) + v * rep) & (all_bits ^ low)
        d = (dp ^ top) - cand
        t = d & top
        m = t - (t >> (B - 1))
        dp = ((dp & m) | (cand & (all_bits ^ m))) & all_bits
    return (dp >> (W * B)) & lane_mask


def swar_value(items, W, total_w):
    # Lane x holds the min weight achieving value exactly x; lanes
    # never exceed INF + max weight <= 2*total_w + 1, so B is chosen
    # to keep every lane < 2**(B-2).
    total_v = 0
    for _, v in items:
        total_v += v
    B = (2 * total_w + 1).bit_length() + 2
    nlanes = total_v + 1
    lane_mask, all_bits, rep, top = _swar_setup(nlanes, B)
    inf = total_w + 1
    dp = rep * inf - inf  # lane 0 = 0, every other lane = INF
    for w, v in items:
        # Lanes below v must not take the candidate: the item alone is
        # worth more than those values.  Force the lane-wise-min mask
        # to zero there, so dp is kept (clearing the candidate to 0
        # would be wrong here: min would pick 0).
        low = (1 << (v * B)) - 1
        cand = ((dp << (v * B)) + w * rep) & all_bits
        d = (dp ^ top) - cand
        t = d & top
        m = (t - (t >> (B - 1))) & (all_bits ^ low)
        # min: take cand where dp >= cand, else dp.
        dp = ((cand & m) | (dp & (all_bits ^ m))) & all_bits
    # Largest x with dp[x] <= W, via one packed comparison:
    # d2's top bit is set exactly where dp[x] >= W + 1, i.e. dp[x] > W.
    d2 = (dp ^ top) - (W + 1) * rep
    good = top ^ (d2 & top)  # top-bit markers of lanes with dp[x] <= W
    pos = good.bit_length() - 1  # lane 0 is always good, so good != 0
    return (pos - (B - 1)) // B


# ------------------------------------------------------------------
# Meet in the middle (n <= ~34): enumerate both halves, Pareto-prune
# each half's subset list, combine with binary search.
# Pruning a subset list is sound: if subset A is dominated by subset
# B (weight <=, value >=), every completion of A is dominated by the
# same completion of B.
# ------------------------------------------------------------------

def _subsets_packed(items, shift):
    # Each subset is one int: (weight << shift) | value.  shift is
    # chosen so every subset value fits below it, hence adding two
    # packed subsets can never carry into the weight part, and the
    # packed ints sort by (weight, value) exactly like tuples.
    res = [0]
    for w, v in items:
        d = (w << shift) | v
        res += [x + d for x in res]
    return res


def _pareto_lists_packed(packed, shift, W):
    packed.sort()
    mask = (1 << shift) - 1
    ws = []
    vs = []
    best = -1
    for p in packed:
        w = p >> shift
        if w > W:
            continue
        v = p & mask
        if v > best:
            best = v
            ws.append(w)
            vs.append(v)
    return ws, vs


def meet_in_middle(items, W):
    n = len(items)
    half = n // 2
    tot_v = 0
    for _, v in items:
        tot_v += v
    shift = tot_v.bit_length() + 1
    lw, lv = _pareto_lists_packed(
        _subsets_packed(items[:half], shift), shift, W)
    rw, rv = _pareto_lists_packed(
        _subsets_packed(items[half:], shift), shift, W)
    ans = 0
    for w1, v1 in zip(lw, lv):
        i = bisect_right(rw, W - w1) - 1
        if i >= 0 and v1 + rv[i] > ans:
            ans = v1 + rv[i]
    return ans


# ------------------------------------------------------------------
# Pareto-frontier DP: last resort for cases outside the stated
# bounds (both DPs too big, n too large for MITM).  States are
# nondominated (weight, value) pairs; the frontier stays small on
# ordinary data and the method is exact whenever it finishes.
# ------------------------------------------------------------------

def pareto_frontier(items, W):
    ws = [0]
    vs = [0]
    for w, v in items:
        nws = []
        nvs = []
        for a, b in zip(ws, vs):
            nw = a + w
            if nw <= W:
                nws.append(nw)
                nvs.append(b + v)
        # Merge the two weight-sorted lists, keeping Pareto-optimal
        # states (weight ascending, value strictly ascending).
        mws = []
        mvs = []
        i = j = 0
        best = -1
        na, nb = len(ws), len(nws)
        while i < na or j < nb:
            if j >= nb or (i < na and ws[i] <= nws[j]):
                cw, cv = ws[i], vs[i]
                i += 1
            else:
                cw, cv = nws[j], nvs[j]
                j += 1
            if cv > best:
                best = cv
                mws.append(cw)
                mvs.append(cv)
        ws, vs = mws, mvs
    return vs[-1] if vs else 0


# ------------------------------------------------------------------
# Core reduction.
#
# Items are sorted by value density (exact order: float sort, then
# adjacent swaps with exact cross-multiplication until no inversion
# remains; bailing out if it does not converge quickly).
# pw/pv are exact prefix weight/value sums.  The fractional (LP)
# bound for capacity C is pv[k] + floor(rem * v[k] / w[k]) where k
# is the break item; it is an upper bound on every integer solution.
#
# Fixing (LB = value of a greedy solution, hence achievable):
#   * item i among the first k (LP-taken): let U be the LP bound of
#     the instance without i.  Every solution without i is <= U, so
#     U < LB implies every optimal solution contains i: fix i IN.
#   * item i past the break: let U be v_i + the LP bound at capacity
#     W - w_i over the other items.  Every solution with i is <= U,
#     so U < LB implies no optimal solution contains i: fix i OUT.
# Both statements are about *every* optimal solution, so all fixings
# hold simultaneously.  Strict inequality is essential: with U == LB
# the greedy solution itself might be the only optimum.
# ------------------------------------------------------------------

def _lp_bound(pw, pv, srt, C):
    k = bisect_right(pw, C) - 1
    if k >= len(srt):
        return pv[-1]
    return pv[k] + ((C - pw[k]) * srt[k][1]) // srt[k][0]


def _lp_bound_skip_taken(pw, pv, srt, i, w, v, W):
    # LP bound of the instance without item i (0-based index i, among
    # the LP-taken prefix).  Removing i frees w capacity, so the new
    # break j satisfies pw[j] <= W + w.
    j = bisect_right(pw, W + w) - 1
    base = pv[j] - v
    if j >= len(srt):
        return base
    rem = W - (pw[j] - w)
    return base + (rem * srt[j][1]) // srt[j][0]


def core_reduce(items, W, tot_w, tot_v):
    """Return (core_items, fixed_value, residual_capacity).

    core_items are the undecided items; fixed_value is the value of
    items proven to be in some optimal solution; the answer is
    fixed_value + solve(core_items, residual_capacity).  May return
    the input unchanged (with 0 fixed) when reduction is not safe or
    not worthwhile.
    """
    n = len(items)
    if n < 2:
        return items, 0, W
    # Sort by value density, descending.  Float keys are only used for
    # the order; the exact order is repaired below, and equal densities
    # are interchangeable for every bound used here.  Sorting indices
    # by a precomputed float list is faster than a key lambda, and
    # sorted() is stable, so the result is deterministic.
    fd = [v / w for w, v in items]
    order = sorted(range(n), key=fd.__getitem__, reverse=True)
    srt = [items[i] for i in order]
    fd = [fd[i] for i in order]
    # Repair the float order exactly: bubble adjacent inversions with
    # cross-multiplication until sorted.  A pair is only checked
    # exactly when the floats do not already separate it by a wide
    # margin (float division is correctly rounded, so a relative gap
    # above 1e-9 cannot be a rounding artefact).  Bail out if it does
    # not converge quickly.
    for _ in range(8):
        swapped = False
        for i in range(n - 1):
            a = fd[i]
            b = fd[i + 1]
            if a <= b * (1.0 + 1e-9):
                x = srt[i]
                y = srt[i + 1]
                if x[1] * y[0] < y[1] * x[0]:
                    srt[i], srt[i + 1] = y, x
                    fd[i], fd[i + 1] = b, a
                    swapped = True
        if not swapped:
            break
    else:
        return items, 0, W
    pw = [0]
    pw.extend(accumulate([w for w, _ in srt]))
    pv = [0]
    pv.extend(accumulate([v for _, v in srt]))
    # Greedy lower bound: density order, take while it fits.
    lb = 0
    rem = W
    max_v = 0
    for w, v in srt:
        if v > max_v:
            max_v = v
        if w <= rem:
            lb += v
            rem -= w
    if max_v > lb:
        lb = max_v
    ub = _lp_bound(pw, pv, srt, W)
    if ub <= lb:
        # Greedy is optimal (ub is an upper bound, lb achievable).
        return [], lb, 0
    # Fixing loop is O(n log n); skip it when the gap is so large
    # that almost nothing can be fixed, or n is huge and the gap is
    # larger than any single item's value.
    if n > 2000 and ub - lb > max_v:
        return items, 0, W
    k = bisect_right(pw, W) - 1  # first k items are LP-taken
    bw, bv = srt[k]  # break item: its density is the LP marginal
    gap = ub - lb
    # Phase 1: cheap sufficient fixing tests, no bisection.  For a
    # taken item i, removing it loses at least w_i*(d_i - d_break)
    # (the freed capacity can only be refilled at the break density
    # or less), so w_i*(d_i - d_break) > gap proves i must be IN.
    # For an untaken item, including it displaces capacity worth at
    # least w_i*d_break, so w_i*d_break - v_i > gap proves i must be
    # OUT.  Both are stated with exact integers and a +1 margin (the
    # LP bound is floored), so they can only fix what the exact tests
    # would fix.  Items failing the cheap test go to phase 2.
    thresh = (gap + 1) * bw
    if n > 500:
        # Probe a spread-out sample first: when almost nothing can be
        # fixed, skip the fixing loop altogether (skipping it never
        # changes the answer).
        step = max(1, n // 128)
        probed = fixed = 0
        for i in range(0, n, step):
            w, v = srt[i]
            probed += 1
            if i < k:
                if v * bw - w * bv > thresh:
                    fixed += 1
            elif w * bv - v * bw > thresh:
                fixed += 1
        if probed and fixed * 4 < probed:
            return items, 0, W
    core = []
    maybe = []
    fixed_v = 0
    fixed_w = 0
    for i, (w, v) in enumerate(srt):
        if i < k:
            if v * bw - w * bv > thresh:
                fixed_v += v
                fixed_w += w
                continue
        elif w * bv - v * bw > thresh:
            continue
        maybe.append((i, w, v))
    # Phase 2: exact LP-bound tests, only for items the cheap test
    # could not decide (usually a small window around the break).
    for i, w, v in maybe:
        if i < k:
            if _lp_bound_skip_taken(pw, pv, srt, i, w, v, W) < lb:
                fixed_v += v
                fixed_w += w
                continue
        else:
            if v + _lp_bound(pw, pv, srt, W - w) < lb:
                continue
        core.append((w, v))
    if len(core) == n:
        return items, 0, W
    return core, fixed_v, W - fixed_w


# ------------------------------------------------------------------
# Dispatch: pick the cheapest exact engine for the (reduced) case.
# Cost estimates are rough nanosecond-scale models, calibrated by
# local benchmarks; they only choose between exact methods, so a
# wrong pick costs time, never correctness.
# ------------------------------------------------------------------

def _est_list(n, size):
    return n * size * 70


def _est_swar(n, lanes, B):
    limbs = max(1, (lanes * B) // 30)
    return n * 14 * (limbs + 40)


def _est_mitm(n):
    return (1 << (n // 2 + 1)) * 400


def solve_reduced(items, W, tot_w, tot_v):
    n = len(items)
    if n == 0 or W == 0:
        return 0
    if tot_w <= W:
        return tot_v
    cost_w = n * W
    cost_v = n * tot_v
    # Meet in the middle when it is plausibly cheapest (its estimate
    # covers the subset enumeration and the sort).
    if n <= 34:
        b_cap = tot_v.bit_length() + 2
        b_val = (2 * tot_w + 1).bit_length() + 2
        best_dp = min(_est_list(n, W), _est_list(n, tot_v),
                      _est_swar(n, W + 1, b_cap),
                      _est_swar(n, tot_v + 1, b_val))
        if _est_mitm(n) < best_dp:
            return meet_in_middle(items, W)
    # Both DPs unbounded: outside the stated bounds -> frontier.
    if cost_w > 4000000 and cost_v > 4000000:
        return pareto_frontier(items, W)
    if cost_w <= cost_v:
        if _est_swar(n, W + 1, tot_v.bit_length() + 2) < _est_list(n, W):
            return swar_capacity(items, W, tot_v)
        return dp_capacity(items, W)
    if _est_swar(n, tot_v + 1, (2 * tot_w + 1).bit_length() + 2) < _est_list(n, tot_v):
        return swar_value(items, W, tot_w)
    return dp_value(items, W, tot_v)


def solve_case(items, W, tot_w, tot_v):
    n = len(items)
    if n == 0 or W == 0:
        return 0
    if tot_w <= W:
        return tot_v
    core, fixed_v, W2 = core_reduce(items, W, tot_w, tot_v)
    if not core:
        return fixed_v
    tot_w2 = 0
    tot_v2 = 0
    for w, v in core:
        tot_w2 += w
        tot_v2 += v
    return fixed_v + solve_reduced(core, W2, tot_w2, tot_v2)


def main():
    if os.path.isdir("/input"):
        names = sorted(os.listdir("/input"))
        name = names[0]
        in_path = "/input/" + name
        base = name[:-3] if name.endswith(".in") else name
        out_path = "/output/" + base + ".out"
    elif len(sys.argv) >= 3:
        in_path, out_path = sys.argv[1], sys.argv[2]
    else:
        in_path, out_path = "/dev/stdin", "/dev/stdout"
    with open(in_path, "rb") as f:
        nums = list(map(int, f.read().split()))
    p = 0
    t = nums[p]
    p += 1
    answers = []
    for _ in range(t):
        n_in = nums[p]
        W = nums[p + 1]
        p += 2
        items = []
        tot_w = 0
        tot_v = 0
        free = 0
        ap = items.append
        for _ in range(n_in):
            w = nums[p]
            v = nums[p + 1]
            p += 2
            if w > W or v <= 0:
                continue
            if w == 0:
                free += v
                continue
            ap((w, v))
            tot_w += w
            tot_v += v
        answers.append(str(free + solve_case(items, W, tot_w, tot_v)))
    data = ("\n".join(answers) + "\n").encode()
    with open(out_path, "wb") as f:
        f.write(data)


if __name__ == "__main__":
    main()
