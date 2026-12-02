"""
AM005 independent verification -- core arithmetic.

Written from the definitions only (SP / ESP as in Wang--Zelinsky,
arXiv:2609.36068, and McCormack--Zelinsky, arXiv:2312.11661v4, Sec. 4).
No code from the author's archives was used (those archives were not
supplied to the reviewer).  All arithmetic is exact integer arithmetic.
"""

from math import isqrt
from collections import Counter


# ---------------------------------------------------------------- primes

def is_prime_trial(n: int) -> bool:
    """Deterministic trial division up to isqrt(n)."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    r = isqrt(n)
    f = 3
    while f <= r:
        if n % f == 0:
            return False
        f += 2
    return True


def is_prime_mr(n: int) -> bool:
    """Deterministic Miller--Rabin (valid for n < 3.3e24 with these bases)."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for q in small:
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factorize(n: int) -> dict:
    f, out = 2, {}
    while f * f <= n:
        while n % f == 0:
            out[f] = out.get(f, 0) + 1
            n //= f
        f += 1 if f == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def divisors(n: int) -> list:
    """Divisors from the factorisation (cross-checked elsewhere by scan)."""
    divs = [1]
    for q, e in factorize(n).items():
        divs = [d * q ** i for d in divs for i in range(e + 1)]
    return sorted(divs)


def divisors_by_scan(n: int) -> list:
    small, large = [], []
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            small.append(d)
            if d != n // d:
                large.append(n // d)
    return small + large[::-1]


def sigma_formula(n: int) -> int:
    s = 1
    for q, e in factorize(n).items():
        s *= (q ** (e + 1) - 1) // (q - 1)
    return s


# ------------------------------------------------- outer / inner sets of m
# Notation of the manuscript: D = D(m), C(T) = {m/d : d in T}, s(T) = sum T.

def enumerate_pairs(m: int, target_a: int, target_b: int, require=None,
                    forbid=None) -> list:
    """
    List EVERY subset T of D(m) with  sum(T) = target_a  and
    sum(m/d for d in T) = target_b.

    Method: depth-first search over the divisors in decreasing order, with
    pruning by the remaining maxima of both coordinates.  This is a complete
    enumeration (every branch that is cut provably contains no solution),
    and it returns the explicit sets, not only a count.
    `require` / `forbid`: optional sets of divisors forced in / out.
    """
    D = sorted(divisors(m), reverse=True)
    require = set(require or ())
    forbid = set(forbid or ())
    n = len(D)
    rem_a = [0] * (n + 1)
    rem_b = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        rem_a[i] = rem_a[i + 1] + (0 if D[i] in forbid else D[i])
        rem_b[i] = rem_b[i + 1] + (0 if D[i] in forbid else m // D[i])
    sols = []
    chosen = []

    def dfs(i, ta, tb):
        if ta < 0 or tb < 0:
            return
        if ta > rem_a[i] or tb > rem_b[i]:
            return
        if i == n:
            if ta == 0 and tb == 0:
                sols.append(sorted(chosen))
            return
        d = D[i]
        # take d
        if d not in forbid:
            chosen.append(d)
            dfs(i + 1, ta - d, tb - m // d)
            chosen.pop()
        # skip d
        if d not in require:
            dfs(i + 1, ta, tb)

    dfs(0, target_a, target_b)
    return sols


def count_pairs_dp(m: int, target_a: int, target_b: int, exclude=()) -> int:
    """Second, structurally different count (cross-check of the DFS):
    meet-in-the-middle on the packed key  a*M + b  with M > sigma(m).
    The packing is injective on sums because every partial second
    coordinate is <= sigma(m) < M, so no carry can occur between the two
    coordinates."""
    import numpy as np
    D = [d for d in divisors(m) if d not in set(exclude)]
    M = sigma_formula(m) + 1
    assert (sigma_formula(m) + 1) * M < 2 ** 62
    keys = [d * M + (m // d) for d in D]
    target = target_a * M + target_b

    def sums(ws):
        arr = np.zeros(1, dtype=np.int64)
        for x in ws:
            arr = np.concatenate([arr, arr + np.int64(x)])
        return arr

    h = len(keys) // 2
    L, R = sums(keys[:h]), sums(keys[h:])
    R.sort()
    need = np.int64(target) - L
    lo = np.searchsorted(R, need, side="left")
    hi = np.searchsorted(R, need, side="right")
    return int((hi - lo).sum())


def orbits_of_C(m: int) -> list:
    """Orbits of d -> m/d on D(m): pairs (d, m/d) with d < m/d, or (r,) for
    r*r == m."""
    out = []
    for d in divisors(m):
        e = m // d
        if d < e:
            out.append((d, e))
        elif d == e:
            out.append((d,))
    return out


def enumerate_symmetric(m: int, target: int) -> list:
    """All T subset of D(m) with C(T) = T and sum(T) = target (explicit)."""
    orbs = orbits_of_C(m)
    w = [sum(o) for o in orbs]
    n = len(orbs)
    rem = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        rem[i] = rem[i + 1] + w[i]
    sols, chosen = [], []

    def dfs(i, t):
        if t < 0 or t > rem[i]:
            return
        if i == n:
            if t == 0:
                sols.append(sorted(x for o in chosen for x in o))
            return
        chosen.append(orbs[i])
        dfs(i + 1, t - w[i])
        chosen.pop()
        dfs(i + 1, t)

    dfs(0, target)
    return sols


# ---------------------------------------- direct (theorem-free) SP / ESP test

def orbit_weights(N: int) -> list:
    """Weights of the orbits of d -> N/d on D(N)."""
    w = []
    for d in divisors(N):
        e = N // d
        if d < e:
            w.append(d + e)
        elif d == e:
            w.append(d)
    return w


def direct_counts_bitset(N: int):
    """Exact numbers of closed subsets S of D(N) with sum 2N, and of those
    containing 1.  Counting DP over orbit weights with a dict (small N)."""
    w = orbit_weights(N)
    target = 2 * N
    # orbit containing 1 is (1, N) with weight N+1 (N > 1)
    w1 = N + 1
    others = list(w)
    others.remove(w1)

    def count(ws, t):
        states = Counter({0: 1})
        for x in ws:
            new = Counter(states)
            for s, c in states.items():
                if s + x <= t:
                    new[s + x] += c
            states = new
        return states.get(t, 0)

    with1 = count(others, target - w1)
    without1 = count(others, target)
    return with1 + without1, with1


def direct_counts_mitm(N: int):
    """Same quantities as direct_counts_bitset, by meet-in-the-middle with
    numpy (exact int64; asserts no overflow).  Theorem-free check."""
    import numpy as np
    w = orbit_weights(N)
    target = 2 * N
    assert 2 * sum(w) < 2 ** 62
    w1 = N + 1
    others = list(w)
    others.remove(w1)

    def sums(ws):
        arr = np.zeros(1, dtype=np.int64)
        for x in ws:
            arr = np.concatenate([arr, arr + np.int64(x)])
        return arr

    def count_targets(ws, targets):
        h = len(ws) // 2
        left, right = ws[:h], ws[h:]
        R = sums(right)
        R.sort()
        totals = [0] * len(targets)
        L = sums(left)
        CH = 1 << 20
        for i in range(0, len(L), CH):
            Lc = L[i:i + CH]
            for ti, t in enumerate(targets):
                need = np.int64(t) - Lc
                lo = np.searchsorted(R, need, side="left")
                hi = np.searchsorted(R, need, side="right")
                totals[ti] += int((hi - lo).sum())
        return totals

    with1, without1 = count_targets(others, [target - w1, target])
    return with1 + without1, with1


# ------------------------------------------------- explicit representation

def build_representation(m, p, k, A, B):
    """Layered set: layer 0 = A, layer k = C(A); interior layers use B (with
    C(B) mirrored in the upper half).  Returns the set of divisors of m p^k."""
    CA = {m // d for d in A}
    CB = {m // d for d in B}
    S = set()
    for j in range(k + 1):
        if j == 0:
            layer = set(A)
        elif j == k:
            layer = CA
        elif 2 * j < k:
            layer = set(B)
        elif 2 * j > k:
            layer = CB
        else:
            layer = set(B)  # middle layer, B must be symmetric
        for d in layer:
            S.add(d * p ** j)
    return S


def check_representation(N, S):
    """Exact verification of: S subset D(N), closed under d->N/d, sum 2N."""
    divides = all(N % d == 0 for d in S)
    closed = all((N // d) in S for d in S)
    total = sum(S)
    return divides, closed, total == 2 * N, (1 in S), (N in S)
