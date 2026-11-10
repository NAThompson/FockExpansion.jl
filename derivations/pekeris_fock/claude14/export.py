import numpy as np
def export(S, extra_unknown, jb, prefix):
    """columns reordered: unknown columns (S.ncol + extra_unknown) first, then the right-hand sides jb {name: col}."""
    order = list(range(S.ncol)) + list(extra_unknown) + list(jb.values())
    pos = {c: i for i, c in enumerate(order)}
    keys = [k for k in S.ent if k[1] in pos]
    I = np.array([k[0] for k in keys], dtype=np.int64); J = np.array([pos[k[1]] for k in keys], dtype=np.int64)
    V = np.array([S.ent[k] for k in keys], dtype=np.float64)
    I.tofile(prefix + ".I"); J.tofile(prefix + ".J"); V.tofile(prefix + ".V")
    open(prefix + ".meta", "w").write("%d %d %d %s\n" % (len(S.rowidx), S.ncol + len(extra_unknown), len(jb), " ".join(jb)))
