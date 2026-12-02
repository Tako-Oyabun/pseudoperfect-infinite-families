#!/usr/bin/env python3
"""
AM005 -- independent verification of the eight families m * p^k.

Usage:  python3 -I verify_families.py OUTDIR
Writes: OUTDIR/certificates_recomputed.csv
        OUTDIR/certificates_recomputed.json
        OUTDIR/explicit_constructions.csv
        OUTDIR/verify_families.log   (also echoed to stdout)
"""
import csv
import json
import os
import sys
import time
from math import isqrt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from am005_core import (is_prime_trial, is_prime_mr, factorize, divisors,
                        divisors_by_scan, sigma_formula, enumerate_pairs,
                        count_pairs_dp, enumerate_symmetric, orbits_of_C,
                        direct_counts_bitset, direct_counts_mitm,
                        build_representation, check_representation)

FAMILIES = [(360, 1087), (420, 1231), (960, 2851), (1200, 3691),
            (4860, 14557), (7080, 20389), (7740, 23017), (14940, 43189)]

# Table 1 and Table 2 of the manuscript, transcribed from the PDF.
TABLE1 = {  # m: (p, t, |D|, s(F), s(C(F)), #F, #G)
    360: (1087, 1170, 24, 83, 451, 1, 1),
    420: (1231, 1344, 24, 113, 505, 1, 1),
    960: (2851, 3048, 28, 197, 1129, 1, 1),
    1200: (3691, 3844, 30, 153, 1445, 1, 1),
    4860: (14557, 15288, 36, 731, 5569, 1, 1),
    7080: (20389, 21600, 32, 1211, 7441, 1, 1),
    7740: (23017, 24024, 36, 1007, 8545, 1, 1),
    14940: (43189, 45864, 36, 2675, 15985, 1, 1),
}
TABLE2 = {  # m: (F, G)
    360: ([1, 10, 12, 24, 36], [10, 18, 20, 36]),
    420: ([1, 7, 21, 84], [7, 12, 35, 60]),
    960: ([1, 12, 32, 40, 48, 64], [10, 12, 80, 96]),
    1200: ([1, 8, 24, 40, 80], [20, 24, 50, 60]),
    4860: ([1, 10, 45, 81, 108, 486], [12, 36, 54, 90, 135, 405]),
    7080: ([1, 30, 118, 236, 354, 472], [8, 24, 295, 885]),
    7740: ([1, 15, 45, 129, 172, 645], [15, 30, 60, 129, 258, 516]),
    14940: ([1, 18, 166, 249, 498, 747, 996],
            [15, 30, 36, 45, 60, 249, 332, 415, 498, 996]),
}
K_EXPLICIT = sorted(set(list(range(1, 41)) + [64, 100, 128]))
K_MANUSCRIPT = [1, 2, 3, 4, 8, 16, 32]

out_dir = sys.argv[1] if len(sys.argv) > 1 else "results"
os.makedirs(out_dir, exist_ok=True)
log_f = open(os.path.join(out_dir, "verify_families.log"), "w")


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    log_f.write(s + "\n")
    log_f.flush()


def mismatch(label, got, want):
    status = "OK" if got == want else "MISMATCH"
    log(f"    [{status}] {label}: computed={got} manuscript={want}")
    return got == want


t_start = time.time()
log("AM005 independent verification -- exact integer arithmetic")
log("Python", sys.version.split()[0])
certs, explicit_rows = [], []
all_ok = True

for idx, (m, p) in enumerate(FAMILIES, 1):
    log("=" * 72)
    log(f"F{idx}: m = {m}, p = {p}")
    rec = {"family": f"F{idx}", "m": m, "p": p}

    # 1. primality (two independent tests)
    pt, pm = is_prime_trial(p), is_prime_mr(p)
    rec["p_prime_trial"], rec["p_prime_mr"] = pt, pm
    log(f"  p prime: trial={pt} miller-rabin={pm}")
    # 2. p does not divide m
    rec["p_divides_m"] = (m % p == 0)
    log(f"  p | m: {rec['p_divides_m']}  (p > m: {p > m})")
    # 3. divisors, sigma
    fm = factorize(m)
    D = divisors(m)
    assert D == divisors_by_scan(m), "divisor lists disagree"
    t = sum(D)
    assert t == sigma_formula(m), "sigma disagrees"
    rec.update(factorization=" * ".join(f"{q}^{e}" for q, e in fm.items()),
               tau=len(D), sigma=t)
    log(f"  m = {rec['factorization']}, |D| = {len(D)}, sigma(m) = {t} "
        f"(formula and direct sum agree)")
    # 4. hypotheses of Theorem 2
    rec["p_le_sigma"] = p <= t
    rec["sigma_le_2p_minus_2"] = t <= 2 * p - 2
    log(f"  p <= sigma(m): {p <= t};  sigma(m) <= 2p-2: {t <= 2*p-2} "
        f"(2p-2 = {2*p-2})")
    rec["six_divides_m"] = (m % 6 == 0)
    log(f"  6 | m (so every m p^k is pseudoperfect): {m % 6 == 0}")

    # 5. outer sets A: s(A) = p, s(C(A)) = 2m - 1
    A_all = enumerate_pairs(m, p, 2 * m - 1)
    A_with1 = [A for A in A_all if 1 in A]
    dp_total = count_pairs_dp(m, p, 2 * m - 1)
    dp_no1 = count_pairs_dp(m, p - 1, 2 * m - 1 - m, exclude=(1,))
    # (A containing 1  <=>  A\{1} has sums p-1 and 2m-1-m, avoiding 1)
    rec["outer_count"] = len(A_all)
    rec["outer_count_with_1"] = len(A_with1)
    rec["outer_count_dp"] = dp_total
    rec["outer_count_with_1_dp"] = dp_no1
    log(f"  outer sets A: DFS={len(A_all)} DP={dp_total}; containing 1: "
        f"DFS={len(A_with1)} DP={dp_no1}")
    F_all = [sorted(set(D) - set(A)) for A in A_all]
    rec["F_sets"] = F_all
    rec["A_sets"] = A_all
    # 6. symmetric middle sets B and paired sets B
    Bsym = enumerate_symmetric(m, p - 1)
    Bpair = enumerate_pairs(m, p - 1, p - 1)
    Bpair_dp = count_pairs_dp(m, p - 1, p - 1)
    G_all = [sorted(set(D) - set(B)) for B in Bsym]
    rec["sym_count"] = len(Bsym)
    rec["G_sets"] = G_all
    rec["B_sym_sets"] = Bsym
    rec["pair_count"] = len(Bpair)
    rec["pair_count_dp"] = Bpair_dp
    log(f"  symmetric B (s=p-1): {len(Bsym)};  paired B "
        f"(s(B)=s(C(B))=p-1): DFS={len(Bpair)} DP={Bpair_dp}")

    # 7. compare with Tables 1 and 2
    T1 = TABLE1[m]
    sF = t - p
    sCF = t - 2 * m + 1
    ok = True
    ok &= mismatch("p", p, T1[0])
    ok &= mismatch("t = sigma(m)", t, T1[1])
    ok &= mismatch("|D|", len(D), T1[2])
    ok &= mismatch("s(F) = t - p", sF, T1[3])
    ok &= mismatch("s(C(F)) = t - 2m + 1", sCF, T1[4])
    ok &= mismatch("#F", len(F_all), T1[5])
    ok &= mismatch("#G", len(G_all), T1[6])
    if F_all:
        F = F_all[0]
        ok &= mismatch("F (Table 2)", F, TABLE2[m][0])
        ok &= mismatch("sum F", sum(F), sF)
        ok &= mismatch("sum C(F)", sum(m // d for d in F), sCF)
    if G_all:
        G = G_all[0]
        ok &= mismatch("G (Table 2)", G, TABLE2[m][1])
        ok &= mismatch("C(G) = G", sorted(m // d for d in G) == G, True)
        ok &= mismatch("sum G = t - p + 1", sum(G), t - p + 1)
    ok &= mismatch("no outer set contains 1", len(A_with1), 0)
    rec["tables_match"] = ok
    all_ok &= ok

    # 8. direct, theorem-free count for k = 1, 2, 3 (where feasible)
    rec["direct"] = {}
    for k in (1, 2, 3):
        N = m * p ** k
        n_orbits = len(divisors(N)) // 2 + (1 if isqrt(N) ** 2 == N
                                             else 0)
        if k == 1:
            pred_sp = len(A_all)
        elif k == 2:
            pred_sp = len(A_all) * len(Bsym)
        else:
            pred_sp = len(A_all) * len(Bpair)
        pred_esp = 0 if k >= 1 and len(A_with1) == 0 else None
        if n_orbits > 54:
            log(f"  direct k={k}: skipped ({n_orbits} orbits, too large "
                f"for exhaustive meet-in-the-middle here)")
            rec["direct"][k] = {"status": "skipped", "orbits": n_orbits}
            continue
        t0 = time.time()
        if N < 3 * 10 ** 6:
            sp, esp = direct_counts_bitset(N)
            meth = "dict-DP"
        else:
            sp, esp = direct_counts_mitm(N)
            meth = "MITM"
        dt = time.time() - t0
        good = (sp == pred_sp) and (esp == pred_esp)
        all_ok &= good
        log(f"  direct k={k} (N={N}, {n_orbits} orbits, {meth}, {dt:.1f}s):"
            f" #SP reps={sp} #ESP reps={esp}  | predicted by Thm 2: "
            f"{pred_sp}/{pred_esp}  -> {'OK' if good else 'MISMATCH'}")
        rec["direct"][k] = {"N": N, "orbits": n_orbits, "method": meth,
                            "sp_reps": sp, "esp_reps": esp,
                            "pred_sp": pred_sp, "pred_esp": pred_esp,
                            "agree": good, "seconds": round(dt, 2)}

    # 9. explicit constructions
    if A_all and Bsym:
        A, B = A_all[0], Bsym[0]
        n_ok = 0
        for k in K_EXPLICIT:
            N = m * p ** k
            S = build_representation(m, p, k, A, B)
            dv, cl, sm, has1, hasN = check_representation(N, S)
            good = dv and cl and sm and not has1 and not hasN
            n_ok += good
            all_ok &= good
            explicit_rows.append({
                "family": f"F{idx}", "m": m, "p": p, "k": k,
                "digits_N": len(str(N)), "size_S": len(S),
                "all_divide_N": dv, "closed": cl, "sum_eq_2N": sm,
                "contains_1": has1, "contains_N": hasN,
                "in_manuscript_list": k in K_MANUSCRIPT, "valid": good})
        log(f"  explicit constructions: {n_ok}/{len(K_EXPLICIT)} valid "
            f"(k in {K_EXPLICIT[0]}..{K_EXPLICIT[-1]}, incl. manuscript "
            f"k = {K_MANUSCRIPT})")
    certs.append(rec)

# 10. pairwise disjointness
log("=" * 72)
dis_ok = True
ps = [p for _, p in FAMILIES]
dis_ok &= len(set(ps)) == len(ps)
for i, (mi, pi) in enumerate(FAMILIES):
    for j, (mj, pj) in enumerate(FAMILIES):
        if i != j and mj % pi == 0:
            dis_ok = False
log(f"Pairwise disjointness (distinct primes, p_i does not divide m_j): "
    f"{dis_ok}")
all_ok &= dis_ok

man_tests = sum(1 for r in explicit_rows if r["in_manuscript_list"]
                and r["valid"])
log(f"Manuscript's 56 explicit tests reproduced: {man_tests}/56")
log(f"Total explicit constructions checked: {len(explicit_rows)}")
log(f"GLOBAL STATUS: {'ALL CHECKS PASSED' if all_ok else 'DISCREPANCY'}")
log(f"elapsed {time.time() - t_start:.1f}s")

# ---- outputs
with open(os.path.join(out_dir, "certificates_recomputed.json"), "w") as f:
    json.dump(certs, f, indent=1)
fields = ["family", "m", "p", "factorization", "tau", "sigma",
          "p_prime_trial", "p_prime_mr", "p_divides_m", "p_le_sigma",
          "sigma_le_2p_minus_2", "six_divides_m", "outer_count",
          "outer_count_dp", "outer_count_with_1", "outer_count_with_1_dp",
          "F", "A", "sym_count", "G", "B_sym", "pair_count", "pair_count_dp",
          "direct_k1", "direct_k2", "direct_k3", "tables_match"]
with open(os.path.join(out_dir, "certificates_recomputed.csv"), "w",
          newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for r in certs:
        row = {k: r.get(k) for k in fields}
        row["F"] = " ".join(map(str, r["F_sets"][0])) if r["F_sets"] else ""
        row["A"] = " ".join(map(str, r["A_sets"][0])) if r["A_sets"] else ""
        row["G"] = " ".join(map(str, r["G_sets"][0])) if r["G_sets"] else ""
        row["B_sym"] = (" ".join(map(str, r["B_sym_sets"][0]))
                        if r["B_sym_sets"] else "")
        for k in (1, 2, 3):
            d = r["direct"].get(k, {})
            row[f"direct_k{k}"] = ("skipped" if d.get("status") == "skipped"
                                   else f"SP={d.get('sp_reps')};"
                                        f"ESP={d.get('esp_reps')}")
        w.writerow(row)
with open(os.path.join(out_dir, "explicit_constructions.csv"), "w",
          newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(explicit_rows[0].keys()))
    w.writeheader()
    w.writerows(explicit_rows)
log_f.close()
sys.exit(0 if all_ok else 1)
