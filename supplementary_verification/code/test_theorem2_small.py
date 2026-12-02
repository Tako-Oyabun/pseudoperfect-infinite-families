#!/usr/bin/env python3
"""
Falsification test of Theorem 2 (and of the exact representation count it
implies) on all small cases.

For every m <= M_MAX, every prime p with p not dividing m, and every k >= 1
with N = m p^k <= N_MAX, the numbers of closed divisor subsets of N with
sum 2N (all / containing 1) are computed DIRECTLY (counting DP over the
orbits {d, N/d}; no use of the layer decomposition), and compared with the
prediction of the layer/carry argument:

   #SP  = #A   * I_k,     #ESP = #A1 * I_k,
   I_1 = 1,  I_k = #Bsym * #Bpair^(k/2 - 1)  (k even),
   I_k = #Bpair^((k-1)/2)  (k odd >= 3),

where A ranges over outer sets (s(A)=p, s(C(A))=2m-1), A1 over those with
1 in A, Bsym over symmetric sets of sum p-1, Bpair over sets with
s(B)=s(C(B))=p-1.  The prediction is only claimed under
sigma(m) <= 2p-2; cases outside that hypothesis are tested separately to
show that the hypothesis is not superfluous.

Usage: python3 -I test_theorem2_small.py OUTDIR
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from am005_core import (divisors, is_prime_trial, enumerate_pairs,
                        enumerate_symmetric, orbit_weights)

M_MAX = 200
N_MAX = 400_000
out_dir = sys.argv[1] if len(sys.argv) > 1 else "results"
os.makedirs(out_dir, exist_ok=True)


def direct_counts(N):
    w = orbit_weights(N)
    T = 2 * N
    w1 = N + 1
    others = list(w)
    others.remove(w1)
    arr = np.zeros(T + 1, dtype=np.int64)
    arr[0] = 1
    for x in others:
        if x <= T:
            arr[x:] = arr[x:] + arr[:T + 1 - x]
    return int(arr[T] + arr[T - w1]), int(arr[T - w1])


def predicted(m, p, k, cache):
    key = (m, p)
    if key not in cache:
        A = enumerate_pairs(m, p, 2 * m - 1)
        A1 = [a for a in A if 1 in a]
        Bs = enumerate_symmetric(m, p - 1)
        Bp = enumerate_pairs(m, p - 1, p - 1)
        cache[key] = (len(A), len(A1), len(Bs), len(Bp))
    nA, nA1, nBs, nBp = cache[key]
    if k == 1:
        I = 1
    elif k % 2 == 0:
        I = nBs * nBp ** (k // 2 - 1)
    else:
        I = nBp ** ((k - 1) // 2)
    return nA * I, nA1 * I


t0 = time.time()
primes = [q for q in range(2, 4000) if is_prime_trial(q)]
stats = {"in_hyp": {"cases": 0, "agree": 0, "sp_true": 0, "sp_not_esp": 0,
                    "by_k": {}},
         "out_hyp": {"cases": 0, "agree": 0, "disagree_examples": []}}
cache = {}
sp_not_esp_examples = []
for m in range(1, M_MAX + 1):
    D = divisors(m)
    sig = sum(D)
    for p in primes:
        if m % p == 0 or p > sig:          # p > sigma(m): never SP (MZ Prop.37)
            continue
        hyp = sig <= 2 * p - 2
        k = 1
        while m * p ** k <= N_MAX:
            N = m * p ** k
            sp, esp = direct_counts(N)
            psp, pesp = predicted(m, p, k, cache)
            agree = (sp == psp and esp == pesp)
            if hyp:
                s = stats["in_hyp"]
                s["cases"] += 1
                s["agree"] += agree
                s["sp_true"] += sp > 0
                bk = s["by_k"].setdefault(str(k), [0, 0])
                bk[0] += 1
                bk[1] += agree
                if sp > 0 and esp == 0:
                    s["sp_not_esp"] += 1
                    sp_not_esp_examples.append((m, p, k, N, sp))
                if not agree:
                    print("!! THEOREM 2 PREDICTION FAILS", m, p, k, sp, esp,
                          psp, pesp, flush=True)
            else:
                s = stats["out_hyp"]
                s["cases"] += 1
                s["agree"] += agree
                if not agree and len(s["disagree_examples"]) < 15:
                    s["disagree_examples"].append(
                        {"m": m, "p": p, "k": k, "sigma": sig,
                         "direct_sp_esp": [sp, esp],
                         "layer_formula_sp_esp": [psp, pesp]})
            k += 1

stats["sp_not_esp_examples_in_hyp"] = sp_not_esp_examples[:50]
stats["params"] = {"M_MAX": M_MAX, "N_MAX": N_MAX}
stats["seconds"] = round(time.time() - t0, 1)
with open(os.path.join(out_dir, "theorem2_small_cases.json"), "w") as f:
    json.dump(stats, f, indent=1)
ih, oh = stats["in_hyp"], stats["out_hyp"]
print(f"Under hypothesis sigma(m) <= 2p-2: {ih['agree']}/{ih['cases']} "
      f"exact count agreements; by k: {ih['by_k']}")
print(f"  SP cases: {ih['sp_true']}; SP-but-not-ESP cases: "
      f"{ih['sp_not_esp']}")
print(f"  first SP-not-ESP examples (m,p,k,N,#reps): "
      f"{sp_not_esp_examples[:10]}")
print(f"Outside the hypothesis (p <= sigma(m) but sigma(m) > 2p-2): "
      f"{oh['agree']}/{oh['cases']} agreements")
print(f"  examples of disagreement: {oh['disagree_examples'][:5]}")
print(f"elapsed {stats['seconds']}s")
