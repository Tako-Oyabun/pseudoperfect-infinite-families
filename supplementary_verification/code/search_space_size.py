#!/usr/bin/env python3
"""
Size of the finite search behind each certificate, to judge whether the
non-ESP claim is human-auditable.  For each family, count the subsets F of
D(m) with s(F) = t - p (first condition only), then how many of them also
satisfy s(C(F)) = t - 2m + 1, and how many of those avoid 1.
Explicit enumeration (DFS over divisors <= t - p).

Usage: python3 -I search_space_size.py OUTDIR
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from am005_core import divisors

FAMILIES = [(360, 1087), (420, 1231), (960, 2851), (1200, 3691),
            (4860, 14557), (7080, 20389), (7740, 23017), (14940, 43189)]
out_dir = sys.argv[1] if len(sys.argv) > 1 else "results"
rows = []
for m, p in FAMILIES:
    D = divisors(m)
    t = sum(D)
    target = t - p
    target2 = t - 2 * m + 1
    cand = sorted([d for d in D if d <= target], reverse=True)
    suffix = [0] * (len(cand) + 1)
    for i in range(len(cand) - 1, -1, -1):
        suffix[i] = suffix[i + 1] + cand[i]
    first_only = []
    cur = []

    def dfs(i, r):
        if r == 0:
            first_only.append(sorted(cur))
            return
        if i == len(cand) or r > suffix[i]:
            return
        if cand[i] <= r:
            cur.append(cand[i])
            dfs(i + 1, r - cand[i])
            cur.pop()
        dfs(i + 1, r)

    dfs(0, target)
    both = [F for F in first_only if sum(m // d for d in F) == target2]
    both_no1 = [F for F in both if 1 not in F]
    row = {"m": m, "p": p, "t": t, "s(F)": target, "s(C(F))": target2,
           "divisors_le_s(F)": len(cand),
           "subsets_with_s(F)": len(first_only),
           "subsets_with_s(F)_avoiding_1": sum(1 for F in first_only
                                               if 1 not in F),
           "subsets_with_both_sums": len(both),
           "with_both_sums_avoiding_1": len(both_no1),
           "solutions": both}
    rows.append(row)
    print(f"m={m:6d} p={p:6d}: s(F)={target:5d}; divisors <= s(F): "
          f"{len(cand):2d}; subsets with s(F): {len(first_only):6d} "
          f"(avoiding 1: {row['subsets_with_s(F)_avoiding_1']:6d}); "
          f"also s(C(F))={target2}: {len(both)}; avoiding 1: {len(both_no1)}")
with open(os.path.join(out_dir, "search_space_size.json"), "w") as f:
    json.dump(rows, f, indent=1)
