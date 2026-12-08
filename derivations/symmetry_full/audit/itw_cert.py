"""Certified-style reruns of the sector-intertwiner counts (audit).

Uses the matrix builder of ../intertwiners.py unchanged except for one line: the cap on the Taylor degree of the
kept equations, DEmax = D - 2, is raised to D - 1, so that with slope=1 (coefficients of order k kept to degree
D - n + k) every *safe* equation is kept (degree <= D - n + |beta| - 2 for the residual monomial d^beta, as in
codex/jet_search.py).  Columns are ordered by theta = degree - 2|alpha| (w=2): low jets = theta <= 0.

Certificate logic (no difference of modular ranks is used):
  * if the high block (theta > 0) has full column rank mod p, it has full column rank over Q, and the kernel of the
    truncated matrix M over Q injects into the low jets; so  #(low jets extending) <= nullity_Q(M) <= nullity_p(M);
  * finite type (n <= 3; finite_type_check.py): a reduced analytic intertwiner whose order-k coefficients vanish to
    degree 2k at the base point is zero.
  Hence  #intertwiners of order <= n, analytic at the base point, modulo A H_A  <=  nullity_p(M).
"hi full" below is J(theta=0) == J(theta_max) == ncols - rank, i.e. no non-pivot column among the high ones.

usage: itw_cert.py A B n D [pt=0] [p=65521] [case=i ...]
"""
import os
import sys
import time

PARENT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
src = open(os.path.join(PARENT, "intertwiners.py")).read()
assert src.count("DEmax = D - 2\n") == 1
src = src.replace("DEmax = D - 2\n", "DEmax = D - 1\n")
ns = {"__name__": "itw_patched", "__file__": os.path.join(PARENT, "intertwiners.py")}
exec(compile(src, "intertwiners_patched", "exec"), ns)
System, CASES = ns["System"], ns["CASES"]

if __name__ == "__main__":
    A, B, n, D = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    opt = dict(a.split("=") for a in sys.argv[5:] if "=" in a and not a.startswith("case="))
    cases = [int(a[5:]) for a in sys.argv if a.startswith("case=")] or list(range(len(CASES)))
    p, ipt = int(opt.get("p", 65521)), int(opt.get("pt", 0))
    for ci in cases:
        tag, vals = CASES[ci]
        t0 = time.time()
        s = System(A, B, n, D, ipt, vals, p, slope=1, w=2)
        rk, J = s.rank(free=True)
        nul = s.ncols - int(s.piv.sum())
        low = int((s.colkey <= 0).sum())
        full = J[0] == J[max(J)] == nul
        print(f"{A}->{B} n<={n} D={D} pt{ipt} p={p} {tag:20s} {s.nrows} x {s.ncols} rank {int(s.piv.sum())} "
              f"low {low} high {s.ncols - low} hi-full {'YES' if full else 'NO '} nullity {nul} J(0) {J[0]} "
              f"-> bound {nul if full else 'none'}  [{time.time()-t0:.0f}s]")
        sys.stdout.flush()
        del s
