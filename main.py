#!/usr/bin/env python3
"""Exact 0/1 knapsack solver for batches of instances.

Reads the single batch file in the input directory (T cases; each case is
N W followed by N weight/value pairs) and writes one maximum total value
per case to the matching file in the output directory.

Method choice per case, by estimated work:
- everything fits: sum the values;
- packed-field DP over capacities or over values, where one Python
  big integer holds the whole DP table and each item is a constant
  number of big-integer operations (fieldwise max/min by SWAR tricks);
- branch and bound with a fractional-knapsack bound when item
  densities differ enough for the bound to bite, with a node budget;
- meet in the middle over integer-encoded subset sums otherwise.
"""

from bisect import bisect_right
from os import environ, listdir, makedirs
from os.path import isfile, join


def swar_capacity(items, cap, bound, max_value):
    """DP over capacities 0..cap, packed into one big integer.

    Field i (from the low end) holds the best value within capacity
    cap - i, so taking an item shifts the table right by its weight
    and fields that would exceed the capacity fall off the top.
    Fields are wide enough that value + max_value never reaches the
    guard bit at the top of a field, which makes the fieldwise max a
    subtraction, a mask expansion, and a select.
    """
    width = (bound + max_value).bit_length() + 1
    full = (1 << ((cap + 1) * width)) - 1
    rep = full // ((1 << width) - 1)
    guard = rep << (width - 1)
    table = 0
    rep_low = {}
    for weight, value in items:
        shift = weight * width
        low = rep_low.get(weight)
        if low is None:
            low = rep >> shift
            rep_low[weight] = low
        cand = (table >> shift) + value * low
        mark = ((table | guard) - cand) & guard
        mask = mark - (mark >> (width - 1))
        table = cand ^ ((table ^ cand) & mask)
    return table & ((1 << width) - 1)


def swar_value(items, cap, total_value, max_weight):
    """DP over values 0..total_value: minimum weight per value.

    Field i holds the lightest weight achieving value total_value - i,
    or cap + 1 when unreachable.  Same packing as the capacity DP,
    with a fieldwise minimum.
    """
    sentinel = cap + 1
    width = (sentinel + max_weight).bit_length() + 1
    # Round the field width up to whole bytes for cheap extraction.
    width = (width + 7) // 8 * 8
    full = (1 << ((total_value + 1) * width)) - 1
    rep = full // ((1 << width) - 1)
    guard = rep << (width - 1)
    table = sentinel * (rep - (1 << (total_value * width)))
    patterns = {}
    for weight, value in items:
        pattern = patterns.get(value)
        if pattern is None:
            low = rep >> (value * width)
            # Fields above total_value - value are not reachable by
            # taking this item; cand holds 0 there, so the second
            # pattern raises them to the sentinel.
            pattern = (low, sentinel * (rep - low))
            patterns[value] = pattern
        low, top = pattern
        cand = (table >> (value * width)) + weight * low
        cand |= top
        mark = ((cand | guard) - table) & guard
        mask = mark - (mark >> (width - 1))
        table = cand ^ ((table ^ cand) & mask)
    # Fields run from the highest value down; the first whose weight
    # fits is the answer.
    raw = table.to_bytes((total_value + 1) * (width // 8), "little")
    step = width // 8
    for index in range(total_value + 1):
        field = int.from_bytes(
            raw[index * step:(index + 1) * step], "little")
        if field <= cap:
            return total_value - index
    return 0


def branch_and_bound(items, cap, budget):
    """Density-ordered DFS with a fractional bound; None past budget."""
    items = sorted(items, key=lambda item: -item[1] / item[0])
    count = len(items)
    weights = [w for w, _ in items]
    values = [v for _, v in items]
    prefix_w = [0] * (count + 1)
    prefix_v = [0] * (count + 1)
    for i in range(count):
        prefix_w[i + 1] = prefix_w[i] + weights[i]
        prefix_v[i + 1] = prefix_v[i] + values[i]
    # Greedy feasible solution as the first incumbent.
    room = cap
    best = 0
    for w, v in items:
        if w <= room:
            room -= w
            best += v
    single = max(values)
    if single > best:
        best = single
    nodes = 0
    stack = [(0, cap, 0)]
    while stack:
        i, room, value = stack.pop()
        nodes += 1
        if nodes > budget:
            return None
        if value > best:
            best = value
        if i >= count:
            continue
        # Fractional bound from prefix sums: take whole items while
        # they fit, then a fraction of the next one.
        j = bisect_right(prefix_w, prefix_w[i] + room, i + 1) - 1
        bound = value + prefix_v[j] - prefix_v[i]
        if j < count:
            bound += values[j] * (room - (prefix_w[j] - prefix_w[i])) \
                // weights[j]
        if bound <= best:
            continue
        stack.append((i + 1, room, value))
        if weights[i] <= room:
            stack.append((i + 1, room - weights[i], value + values[i]))
    return best


def meet_in_the_middle(items, cap):
    """Subset sums encoded as single integers (weight << bits | value)."""
    total_value = sum(v for _, v in items)
    bits = max(1, total_value.bit_length())
    mask = (1 << bits) - 1
    half = len(items) // 2

    def frontier(part):
        sums = [0]
        for w, v in part:
            delta = (w << bits) | v
            sums += [s + delta for s in sums]
        sums.sort()
        weights = []
        values = []
        best = -1
        for s in sums:
            v = s & mask
            if v > best:
                w = s >> bits
                if w <= cap:
                    weights.append(w)
                    values.append(v)
                    best = v
        return weights, values

    a_weights, a_values = frontier(items[:half])
    b_weights, b_values = frontier(items[half:])
    if len(a_weights) > len(b_weights):
        a_weights, a_values, b_weights, b_values = \
            b_weights, b_values, a_weights, a_values
    answer = 0
    for w, v in zip(a_weights, a_values):
        i = bisect_right(b_weights, cap - w) - 1
        total = v + b_values[i]
        if total > answer:
            answer = total
    return answer


def prune_by_weight(items, cap):
    """Keep, per weight, only the copies that can ever fit together."""
    groups = {}
    for w, v in items:
        group = groups.get(w)
        if group is None:
            groups[w] = [v]
        else:
            group.append(v)
    kept = []
    for w, values in groups.items():
        values.sort(reverse=True)
        kept += [(w, v) for v in values[:cap // w]]
    return kept


def prune_by_value(items, cap):
    """Keep, per value, only the lightest copies that can fit together."""
    groups = {}
    for w, v in items:
        group = groups.get(v)
        if group is None:
            groups[v] = [w]
        else:
            group.append(w)
    kept = []
    for v, weights in groups.items():
        weights.sort()
        used = 0
        for w in weights:
            used += w
            if used > cap:
                break
            kept.append((w, v))
    return kept


def solve_case(weights, values, cap):
    if cap <= 0 or not weights:
        return 0
    if max(weights) <= cap and sum(weights) <= cap:
        return sum(values)
    items = [(w, v) for w, v in zip(weights, values) if w <= cap and v]
    if not items:
        return 0
    count = len(items)
    total_weight = 0
    total_value = 0
    max_weight = 0
    max_value = 0
    for w, v in items:
        total_weight += w
        total_value += v
        if w > max_weight:
            max_weight = w
        if v > max_value:
            max_value = v
    if total_weight <= cap:
        return total_value
    eff_cap = cap if cap < total_weight else total_weight
    bound = min(total_value, min(count, eff_cap) * max_value)
    cap_width = (bound + max_value).bit_length() + 1
    cap_cost = count * (eff_cap + 1) * cap_width
    val_width = (cap + 1 + max_weight).bit_length() + 1
    val_cost = count * (total_value + 1) * val_width
    if count <= 34 and cap_cost > 4_000_000 and val_cost > 4_000_000:
        # Neither DP is cheap: search.  Branch and bound only when
        # densities spread out enough for its bound to prune.
        densities = [v / w for w, v in items]
        if max(densities) > 2.0 * min(densities):
            answer = branch_and_bound(items, cap, 12000)
            if answer is not None:
                return answer
        return meet_in_the_middle(items, cap)
    if cap_cost > 200_000_000 and val_cost > 200_000_000:
        # Outside the stated bounds neither table is safe to build;
        # search instead of allocating an enormous packed table.
        densities = [v / w for w, v in items]
        if max(densities) > 2.0 * min(densities):
            answer = branch_and_bound(items, cap, 200000)
            if answer is not None:
                return answer
        if count <= 40:
            return meet_in_the_middle(items, cap)
        answer = branch_and_bound(items, cap, 2_000_000)
        if answer is not None:
            return answer
        # Exact Pareto frontier over encoded (weight, value) pairs.
        bits = max(1, total_value.bit_length())
        mask = (1 << bits) - 1
        frontier = [0]
        for w, v in items:
            delta = (w << bits) | v
            merged = frontier + [s + delta for s in frontier
                                 if (s >> bits) + w <= cap]
            merged.sort()
            frontier = []
            best = -1
            for s in merged:
                if (s & mask) > best:
                    frontier.append(s)
                    best = s & mask
        return frontier[-1] & mask
    if cap_cost <= val_cost:
        if count > 2000 and eff_cap * 4 < count:
            items = prune_by_weight(items, eff_cap)
            count = len(items)
            total_value = sum(v for _, v in items)
            max_value = max(v for _, v in items)
            bound = min(total_value, min(count, eff_cap) * max_value)
        return swar_capacity(items, eff_cap, bound, max_value)
    if count >= 200 and total_value <= 4 * count:
        items = prune_by_value(items, cap)
        total_value = sum(v for _, v in items)
        max_weight = max(w for w, _ in items)
    return swar_value(items, cap, total_value, max_weight)


def solve_batch(numbers):
    cases = numbers[0]
    pos = 1
    answers = []
    for _ in range(cases):
        count = numbers[pos]
        cap = numbers[pos + 1]
        pos += 2
        end = pos + 2 * count
        answers.append(solve_case(
            numbers[pos:end:2], numbers[pos + 1:end:2], cap))
        pos = end
    return answers


def main():
    input_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    makedirs(output_dir, exist_ok=True)
    for name in sorted(listdir(input_dir)):
        path = join(input_dir, name)
        if not isfile(path):
            continue
        with open(path, "rb") as handle:
            numbers = list(map(int, handle.read().split()))
        answers = solve_batch(numbers) if numbers else []
        stem = name[:-3] if name.endswith(".in") else name
        payload = "".join("%d\n" % answer for answer in answers)
        with open(join(output_dir, stem + ".out"), "w") as handle:
            handle.write(payload)


if __name__ == "__main__":
    main()
