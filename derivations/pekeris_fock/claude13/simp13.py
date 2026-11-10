# Collect the assembled sectors in the atoms {1, L, W, chi} (exact, sympy). Q = xi*sigma.
import sympy as S
pi, G = S.pi, S.Catalan
s, v, Q, xi, L, W, chi, Y0, Y2 = S.symbols('s v Q xi L W chi Y40 Y42')
R = S.Rational
Y4 = {1: ((-10 - 3*pi)/(864*pi), (-92 - 27*pi + 144*G)/(432*pi)),
      2: ((-15*pi - 44)/(864*pi), (-1053*pi - 3280 + 5040*G)/(10800*pi)),
      3: ((-58 - 17*pi + 96*G)/(432*pi), (-44 - 13*pi + 48*G)/(216*pi)),
      4: ((-360 - 91*pi + 480*G)/(3600*pi), (120 + 67*pi + 240*G)/(1800*pi)),
      5: ((-15*pi - 37)/(10800*pi), (-15*pi - 37)/(2700*pi)),
      6: ((-9*pi - 22 + 36*G)/(108*pi), (-9*pi - 22 + 36*G)/(27*pi))}
raw = {1: -(pi + 1)/(48*pi) - (Q*(12 + 4*s - 12*xi**2) - 6*s*v)/48 - Y2*L/6 + W/(12*pi),
       2: -(7*pi + 10)/(240*pi) - (Q*(60 + 52*s - 84*xi**2) - 42*s*v)/240 - 7*Y2*L/30 + W/(6*pi),
       3: -(pi + 1)/(24*pi) - (Q*(-4 + 12*s - 4*xi**2) - 2*s*v)/24 - (Y0 + Y2)*L/9 + W/(6*pi),
       4: -R(1, 40) - (Q*(-12 + 12*s + 4*xi**2) - 2*s*v)/40 - (Y0 + Y2)*L/15,
       5: -1/(240*pi) - Q/30 + W/(60*pi),
       6: -(3*pi + 4)/(24*pi) - (Q*(8 + 24*s - 24*xi**2) - 12*s*v)/24 - (Y0 + 4*Y2)*L/6 + 2*W/(3*pi)}
F = {k: raw[k] + Y4[k][0]*Y0 + Y4[k][1]*Y2 for k in raw}
L4chi = (2*F[6]/3 + 2*(pi - 2)*v/(15*pi) - chi + (3*pi - 8)/(45*pi)*(Y0 + 4*Y2))/20
M1 = -(2*pi - 19)*v/(225*pi) - (4*F[1] + F[2])/18 - (6*F[3] - F[4])/36 - 2*F[5]/3 + 2*L4chi
B = (pi - 2)/(3*pi)
def show(name, e):
    e = S.expand(e.subs(xi**2, 1 - v))
    print('==', name)
    for a in (L, W, chi):
        c = S.factor(e.coeff(a, 1)); print('  coeff', a, ':', c)
    r = e.subs({L: 0, W: 0, chi: 0})
    print('  Q part:', S.factor(r.coeff(Q, 1)))
    r0 = r.coeff(Q, 0)
    print('  Y40:', S.factor(S.simplify(r0.coeff(Y0, 1))), ' Y42:', S.factor(S.simplify(r0.coeff(Y2, 1))))
    print('  rest:', S.collect(S.expand(r0.subs({Y0: 0, Y2: 0})), [s, v]))
for k in F: show(f'F{k}', F[k])
show('L4chi', L4chi)
show('M1 (Z^1 E-coefficient)', M1)
show('psi41z2 pure = B(5F4/6 - F3 + F5 - F1)', B*(5*F[4]/6 - F[3] + F[5] - F[1]))
show('Z1 piece (3F3-2F4)/36', (3*F[3] - 2*F[4])/36)
show('Z3 piece (2F1+5F2)/18', (2*F[1] + 5*F[2])/18)
