from feyn2 import *
for name, T in (('Phi0', PHI0), ('Phi1', PHI1), ('Phi2', PHI2)):
    for r in (1, 2):
        e = sp.expand(Jr(T, r, z))
        # collect by transcendental
        li2 = sp.polylog(2, z); lg = sp.log(1 - z); l1k = sp.log(1 + k2)
        c2 = sp.factor(e.coeff(li2)); rest = sp.expand(e - e.coeff(li2) * li2)
        c1 = sp.factor(rest.coeff(lg)); rest = sp.expand(rest - rest.coeff(lg) * lg)
        ck = sp.factor(rest.coeff(l1k)); rest = sp.factor(sp.expand(rest - rest.coeff(l1k) * l1k))
        print(f"{name} r={r}:\n  Li2(z) * [{c2}]\n  log(1-z) * [{c1}]\n  log(1+k2) * [{ck}]\n  + {rest}")
