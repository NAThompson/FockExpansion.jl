from wordpde import *
import numpy as np, math, sys
wmax=int(sys.argv[1]); deg=int(sys.argv[2])
S = System(wmax, deg)
jp0 = S.add_source_column({('', ''): pscale(pmul(MFAC, pmul(S4D, Y40)), -1)})
jp2 = S.add_source_column({('', ''): pscale(pmul(MFAC, pmul(S4D, Y42)), -1)})
# T1 * S4D
T1D = pscale(pmul(cosp(1,1), padd(sinp(1,0), sinp(0,1), -1)), 2)
phi,eta=0.3,-0.2
al=2*phi+2*eta+math.pi/2; be=2*eta-2*phi+math.pi
sig=math.cos(al/2)+math.sin(al/2); xi=math.sqrt(1-math.sin(al)*math.cos(math.acos(math.cos(be)/math.sin(al)))) 
print("T1D check", real_poly_eval(T1D,phi,eta), sig/math.sqrt(1-math.cos(be))*(math.sin(4*phi)-math.sin(4*eta)))
jb = S.add_source_column(S.rhs_poly({('', ''): T1D}, premult=True))
M = S.matrix().toarray()
print(M.shape)
A = M[:, :jb]; b = M[:, jb]
u, sv, vt = np.linalg.svd(A, full_matrices=False)
print("sv tail", sv[-12:], "rank", (sv>1e-9*sv[0]).sum(), "of", A.shape[1])
x, res, rk, _ = np.linalg.lstsq(A, b, rcond=1e-10)
print("resid", np.linalg.norm(A@x-b), np.linalg.norm(b), "p0,p2", x[jp0], x[jp2], -2/(3*math.pi), 2-8/(3*math.pi))
