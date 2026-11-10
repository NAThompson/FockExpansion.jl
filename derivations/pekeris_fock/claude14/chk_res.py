# resonance check: (L4+)^1 of l^2 log l (cubic numerators) already contains Li2(z); l^(n-1) log l for n <= 2 does not
from feyn2 import *
T = PHI1
for n in (1, 2, 3, 4):
    e = sp.expand(Jr(T, 1, z))
    print("l^%d log l, r = 1: Li2 coefficient =" % (n - 1), sp.factor(e.coeff(sp.polylog(2, z))))
    T = shift_terms(T)
