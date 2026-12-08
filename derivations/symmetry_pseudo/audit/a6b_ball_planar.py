"""Ball certificate, S sector (plane z = 0, L = 0): the in-plane components of the DIRECT kick functional on three
planar orbits have a non-zero 3x3 determinant (rank 3 = dimension of the in-plane directions tangent to the shell),
and the normal components vanish.  Points of my own: one with E != 0, one with E = 0 (exact Gaussian-rational null p).
Run: ~/.venvs/sao/bin/python a6b_ball_planar.py > out_a6b_ball_planar.txt
"""
from ballcore import *
Q = fmpq
show = lambda x: x.str(10)
zero = [acb(0)] * 6
par = [(acb(Q(1, 2), Q(1, 3)), acb(Q(-1, 3)), acb(Q(1, 5), Q(1, 4))), (acb(Q(-1, 4), Q(1, 3)), acb(Q(2, 3)), acb(Q(1, 6), Q(1, 4))),
       (acb(Q(2, 5), Q(1, 3)), acb(Q(1, 7)), acb(Q(-1, 3), Q(1, 4)))]
cases = [("E != 0", [acb(Q(3, 4)), acb(Q(-2, 5)), acb(0), acb(Q(1, 3)), acb(Q(5, 7)), acb(0)]),
         # null: p1 = (3, 4), p2 = (5i cos, 5i sin) with (cos, sin) = (5/13, 12/13): a + b = 25 - 25 = 0
         ("E = 0 (null p)", [acb(3), acb(4), acb(0), acb(0, Q(25, 13)), acb(0, Q(60, 13)), acb(0)])]
for name, p in cases:
    print(f"[{name}]  2T = {show(dot(p, p))},  pi_z = {show(p[0] * p[4] - p[1] * p[3])}", flush=True)
    rows = []
    for al, be, ga in par:
        K = period_ball(leafb(zero, p, al, be, ga), p)
        rows.append(K)
        print(f"    normal components: {show(K[2])}, {show(K[5])};  K.p = {show(dot(K, p))}", flush=True)
    for cols in ([0, 1, 3], [1, 3, 4]):
        det = acb_mat([[r[j] for j in cols] for r in rows]).det()
        print(f"    in-plane kicks, columns {cols}: det = {show(det)};  contains 0: {det.contains(0)}", flush=True)
