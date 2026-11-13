"""Characteristic-zero certificate for the high-jet freedoms of brute_force.py (README 6).

brute_force.py (weighted, slope=1, D = 2n+5) reports the projected kernel dimension

    J = l - rank(M) + rank(M_hi)        (M = [M_hi | M_lo], l = number of low columns)

modulo a prime.  rank_p(M) <= rank_Q(M), but rank_p(M_hi) <= rank_Q(M_hi) goes the wrong way
(Codex, REVIEW_2 section 3).  This script pins rank_Q(M_hi) from above:

  * Structural fact, asserted term by term from the templates: with slope = 1 the columns of
    the two top degree layers (a_alpha y^m with |m| = D_k or D_k - 1, k = |alpha|,
    D_k = D - (n-k)) receive contributions only from the kinetic terms of H o (a d^alpha):
    every term containing the potential lands in an equation that was dropped.  Hence these
    columns of M are the same small-integer columns for every potential, every coupling and
    every base point.
  * For that integer matrix K (split by layer and by the parity of alpha + m under the three
    reflections, which the kinetic part and the reduction xi_1^2 -> -xi_2^2 - xi_3^2 preserve)
    a kernel basis is computed modulo three 62-bit primes, lifted by CRT and rational reconstruction, and
    VERIFIED EXACTLY in integer arithmetic.  The basis vectors are in reduced echelon form
    (each has its own free coordinate), hence independent over Q.

Result: N exact rational kernel vectors of M_hi supported on the top two layers.  Then
    rank_Q(M_hi) <= #hi - N,   J_Q <= l - rank_p(M) + #hi - N,
and if N equals the modular nullity of M_hi (= Jw(max) - Jw(0) in the brute_force output) the
modular Jw(0) is a valid upper bound over Q, for all potentials and base points at once.

Cross-check (n <= 4): the corresponding columns of the matrix that brute_force.py builds for
helium are compared entry by entry with the kinetic integer columns (needs ./modrank).

usage: python hi_kernel_certificate.py [nmax=6]
"""
import sys
import itertools
import importlib.util
import os
from math import gcd, isqrt
from flint import nmod_mat

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("bf", os.path.join(HERE, "brute_force.py"))
bf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bf)

from flint import fmpz


def prevprime(x):
    while not fmpz(x).is_prime():
        x -= 2
    return x


PRIMES = [prevprime(2**62 - 1)]
PRIMES.append(prevprime(PRIMES[0] - 2))
PRIMES.append(prevprime(PRIMES[1] - 2))
PP = PRIMES[0] * PRIMES[1] * PRIMES[2]  # kernel entries are lifted from three 62-bit primes (CRT)


def ratrec(x, p, bound):
    """x mod p -> (num, den) with |num|, den <= bound, or None."""
    r0, r1, s0, s1 = p, x % p, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    if s1 < 0:
        r1, s1 = -r1, -s1
    return (r1, s1) if gcd(r1, s1) == 1 else None


def certificate(n, D=None, slope=1, log=print):
    D = 2 * n + 5 if D is None else D
    A = bf.reduced_indices(n)
    B = bf.reduced_indices(n + 1)
    tmpl = {a: bf.template(a) for a in A}
    Dk = {k: D - slope * (n - k) for k in range(n + 1)}
    DEb = {b: D - 2 for b in B}
    for a in A:
        for (beta, kappa) in tmpl[a]:
            DEb[beta] = min(DEb[beta], Dk[sum(a)] - sum(kappa))
    # structural assertion: potential terms never reach a kept equation from the two top layers,
    # and both layers lie in the high block (degree > 2|alpha|)
    for a in A:
        k = sum(a)
        assert Dk[k] - 1 > 2 * k
        for (beta, kappa), terms in tmpl[a].items():
            for us, c in terms.items():
                if us != () and c != 0:
                    assert Dk[k] - 1 - sum(kappa) > DEb[beta], (a, beta, kappa, us)
    # kinetic columns, grouped by (layer, parity)
    blocks = {}
    for a in A:
        k = sum(a)
        for layer in (0, 1):
            d = Dk[k] - layer
            for m in itertools.product(range(d + 1), repeat=3):
                if sum(m) != d:
                    continue
                col = {}
                for (beta, kappa), terms in tmpl[a].items():
                    c = terms.get((), 0)
                    if c == 0 or any(m[i] < kappa[i] for i in range(3)) or d - sum(kappa) > DEb[beta]:
                        continue
                    fall = 1
                    for i in range(3):
                        for s in range(kappa[i]):
                            fall *= m[i] - s
                    key = (beta, bf.sub(m, kappa))
                    col[key] = col.get(key, 0) + c * fall
                par = tuple((a[i] + m[i]) % 2 for i in range(3))
                blocks.setdefault((layer, par), []).append(((a, m), col))
    total, ncols = 0, 0
    bound = isqrt(PP // 2) - 1
    for key in sorted(blocks):
        cols = blocks[key]
        rows = {}
        for _, col in cols:
            for r in col:
                rows.setdefault(r, len(rows))
        nr, nc = max(len(rows), 1), len(cols)
        ncols += nc
        Rs, pivs = [], []
        for pr in PRIMES:
            ent = [0] * (nr * nc)
            for j, (_, col) in enumerate(cols):
                for r, v in col.items():
                    ent[rows[r] * nc + j] = v % pr
            R, rank = nmod_mat(nr, nc, ent, pr).rref()
            piv, j = [], 0
            for i in range(rank):
                while int(R[i, j]) == 0:
                    j += 1
                piv.append(j)
                j += 1
            Rs.append(R)
            pivs.append(piv)
        assert pivs[0] == pivs[1] == pivs[2]
        piv = pivs[0]
        rank = len(piv)
        free = [j for j in range(nc) if j not in set(piv)]
        cof = [(PP // pr) * pow(PP // pr, -1, pr) for pr in PRIMES]
        good = 0
        for f in free:
            # kernel vector: v[f] = 1, v[piv_i] = -R[i, f]
            fr = [ratrec(-sum(int(Rs[t][i, f]) * cof[t] for t in range(3)) % PP, PP, bound) for i in range(rank)]
            if any(x is None for x in fr):
                continue
            den = 1
            for _, q in fr:
                den = den * q // gcd(den, q)
            v = {f: den}
            for (num, q), pj in zip(fr, piv):
                if num:
                    v[pj] = num * (den // q)
            res = {}
            for j, val in v.items():  # exact integer check K v = 0
                for r, c in cols[j][1].items():
                    res[r] = res.get(r, 0) + c * val
            if all(x == 0 for x in res.values()):
                good += 1
        total += good
        log(f"  n={n} layer {key[0]} parity {key[1]}: {nc:5d} columns, {len(rows):5d} equations, rank mod p {rank:5d}, "
            f"nullity {nc - rank:4d}, exact kernel vectors verified {good:4d}")
        assert good == nc - rank
    nhi = sum(1 for a in A for m in itertools.product(range(Dk[sum(a)] + 1), repeat=3)
              if 2 * sum(a) < sum(m) <= Dk[sum(a)])
    log(f"n={n} D={D} slope={slope}: top two layers {ncols} columns; high block {nhi} columns; "
        f"EXACT high-only kernel vectors N = {total}  =>  rank_Q(M_hi) <= {nhi - total} for every potential")
    return total


def crosscheck(n, case=12, log=print):
    """the top-two-layer columns of the matrix actually built by brute_force.py for a potential
    (default: helium at E0) equal the kinetic integer columns used above, entry by entry mod p."""
    import numpy as np
    D, slope = 2 * n + 5, 1
    bf.run(n, D, 0, [bf.CASES[case]], keep=True, slope=slope, weighted=True, log=lambda s: None)
    fn = os.path.join(os.environ.get("SAO_TMP", "/tmp"), f"sao_{os.getpid()}.bin")
    nr, nc, p = (int(v) for v in np.fromfile(fn, dtype=np.int64, count=3))
    M = np.fromfile(fn, dtype=bf.DT, offset=24).reshape(nr, nc)
    os.remove(fn)
    os.remove(fn + ".piv")
    A = bf.reduced_indices(n)
    B = bf.reduced_indices(n + 1)
    tmpl = {a: bf.template(a) for a in A}
    Dk = {k: D - slope * (n - k) for k in range(n + 1)}
    DEb = {b: D - 2 for b in B}
    for a in A:
        for (beta, kappa) in tmpl[a]:
            DEb[beta] = min(DEb[beta], Dk[sum(a)] - sum(kappa))
    DE = max(DEb.values())
    monsE = [m for m in itertools.product(range(DE + 1), repeat=3) if sum(m) <= DE]
    monsE.sort(key=sum)
    iE = {m: i for i, m in enumerate(monsE)}
    nE = {d: sum(1 for m in monsE if sum(m) <= d) for d in range(-1, DE + 1)}
    rowbase, tot = {}, 0
    for b in B:
        rowbase[b] = tot
        tot += nE[max(DEb[b], -1)]
    cols = [(ia, m) for ia, a in enumerate(A)
            for m in itertools.product(range(Dk[sum(a)] + 1), repeat=3) if sum(m) <= Dk[sum(a)]]
    cols.sort(key=lambda c: -(sum(c[1]) - 2 * sum(A[c[0]])))
    assert tot == nr and len(cols) == nc
    checked = 0
    for j, (ia, m) in enumerate(cols):
        a = A[ia]
        if sum(m) < Dk[sum(a)] - 1:
            continue
        col = np.zeros(nr, dtype=np.int64)
        for (beta, kappa), terms in tmpl[a].items():
            c = terms.get((), 0)
            if c == 0 or any(m[i] < kappa[i] for i in range(3)) or sum(m) - sum(kappa) > DEb[beta]:
                continue
            fall = 1
            for i in range(3):
                for s_ in range(kappa[i]):
                    fall *= m[i] - s_
            col[rowbase[beta] + iE[bf.sub(m, kappa)]] += c * fall
        assert np.array_equal(col % p, M[:, j].astype(np.int64)), (a, m)
        checked += 1
    log(f"n={n}: {checked} top-layer columns of the {bf.CASES[case][0]} matrix equal the kinetic integer columns (mod {p})")


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    for n in range(2, nmax + 1):
        certificate(n, log=lambda s: (print(s), sys.stdout.flush()))
    for n in range(2, min(nmax, 4) + 1):
        crosscheck(n)
