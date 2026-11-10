# word-space forms of the atoms and sources
from wordpde import *
import math

def wadd(A, B, c=1):
    R = dict(A)
    for u, P in B.items():
        R[u] = padd(R.get(u, {}), P, c)
    return {u: P for u, P in R.items() if P}

def wmulpoly(A, P):
    return {u: pmul(P, Q) for u, Q in A.items()}

def lin(terms):  # [(coef, w1, w2)] -> word function with constant coefficients
    R = {}
    for c, w1, w2 in terms:
        R = wadd(R, {(w1, w2): {(0, 0): complex(c)}})
    return R

# L - log(2 sqrt 2) = I_c(phi) + I_c(eta)
L0 = lin([(1, 'c', ''), (1, '', 'c')])
# U' = u(phi) + u(eta) = U4 + pi * U1,  u = 4(I_0s + I_0c - I_0p - I_0m) + pi (I_m - I_p)
U4 = lin([(4, '0s', ''), (4, '0c', ''), (-4, '0p', ''), (-4, '0m', ''), (4, '', '0s'), (4, '', '0c'), (-4, '', '0p'), (-4, '', '0m')])
U1 = lin([(1, 'm', ''), (-1, 'p', ''), (1, '', 'm'), (-1, '', 'p')])
SD = sinp(1, -1)                 # sin(2phi - 2eta) = xi sqrt(1+v)
PH = lin([(1, '0', '')]); ET = lin([(1, '', '0')])
# W = c v U' + 4 v sin(2phi-2eta) (phi - eta) - 4 s c (phi + eta) = WA + pi * WB
WA = wadd(wadd(wmulpoly(U4, CV), wmulpoly(wadd(PH, ET, -1), pscale(pmul(V_, SD), 4))), wmulpoly(wadd(PH, ET), pscale(pmul(S_, C_), -4)))
WB = wmulpoly(U1, CV)
def const(P):
    return {('', ''): P}
