"""out_itw_cert.txt -> out_itw_table.txt : certified upper bounds (nullity mod p with full-column-rank high block)."""
import re
import collections

short = ["kin", "kin,E", "Z1", "Z1,E", "Z1Z2", "Z1Z2,E", "lam", "lam,E", "Z1lam", "Z1lam,E", "generic", "He E0", "He E=0"]
tags = ["kinetic (E=0)", "kinetic, E", "Z1 (E=0)", "Z1, E", "Z1,Z2 (E=0)", "Z1,Z2, E", "lam (E=0)", "lam, E", "Z1,lam (E=0)",
        "Z1,lam, E", "generic Z1,Z2,lam,E", "helium at E0", "helium at E=0"]
rx = re.compile(r"(\w+)->(\w+) n<=(\d) D=(\d+) pt(\d) p=(\d+) (.*?)\s+(\d+) x (\d+) rank (\d+) low (\d+) high (\d+) hi-full (\w+)\s+nullity (\d+)")
R = collections.defaultdict(list)
bad, notfull, other = [], [], []
for line in open("out_itw_cert.txt"):
    m = rx.match(line)
    if not m:
        other.append(line.rstrip())
        continue
    A, B, n, D, pt, p, tag, nr, nc, rk, low, high, full, nul = m.groups()
    ci = tags.index(tag.strip())
    if full != "YES":
        notfull.append(line.rstrip())
        continue
    R[(A, B, int(n), ci)].append((int(nul), int(pt), int(p), int(nr), int(nc)))
pairs = []
for (A, B, n, ci) in R:
    if (A, B) not in pairs:
        pairs.append((A, B))
out = ["Certified upper bounds for the number of intertwiners H_B D = R H_A of order <= n modulo A H_A, analytic near the",
       "base point (itw_cert.py: nullity mod p of the truncated matrix, high block of full column rank in every run,",
       "finite-type lemma finite_type_check.py).  Several runs of one entry: all values listed if they differ.", ""]
for n in (1, 2, 3):
    out.append(f"== order n <= {n} ==")
    out.append(f"{'A->B':9s}" + "".join(f"{s:>9s}" for s in short))
    for A, B in pairs:
        row = f"{A+'->'+B:9s}"
        for ci in range(13):
            v = sorted({r[0] for r in R.get((A, B, n, ci), [])})
            row += f"{'/'.join(map(str, v)) if v else '-':>9s}"
            if ci >= 8 and v and v != [1 if A == B else 0]:
                bad.append((A, B, n, short[ci], v))
        out.append(row)
    out.append("")
out.append(f"runs parsed: {sum(len(v) for v in R.values())}; runs without full-rank high block: {len(notfull)}; unparsed lines: {len(other)}")
out.append("entries with two runs (second base point, p = 65519): " + str(sum(1 for v in R.values() if len(v) > 1)))
out.append("Z1*lam != 0 columns vs prediction (1 if A = B else 0): " + ("ALL AGREE" if not bad else f"DEVIATIONS {bad}"))
out += notfull + other
open("out_itw_table.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
