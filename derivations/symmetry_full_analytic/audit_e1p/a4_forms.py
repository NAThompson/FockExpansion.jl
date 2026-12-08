"""Closed forms of degree -1 in O.dx: Euler contraction, and the 1/t coefficient at t = infinity of the pullback
to a free line q + t p.  Claim used in E1': for omega closed, homogeneous of degree -1 (coefficients), with
coefficients in O = C[q][1/r1, 1/r2, 1/r12]:  iota_Eul omega is a constant, and
     omega(q + t p)(p) = (iota_Eul omega)(p)/t + O(1/t^2)   for p off Q1 Q2 Q12 = 0,
so a character-odd component has no 1/t term.  Controls: a non-closed form (contraction not constant) and a
form with a pole on a divisor through the direction p (expansion fails)."""
import sympy as sp
q = sp.symbols('x1:7', real=True); p = sp.symbols('p1:7', real=True); t, u = sp.symbols('t u', positive=True)
Q1 = q[0]**2+q[1]**2+q[2]**2; Q2 = q[3]**2+q[4]**2+q[5]**2; Q12 = sum((q[i]-q[i+3])**2 for i in range(3))
r1, r2, r12 = sp.sqrt(Q1), sp.sqrt(Q2), sp.sqrt(Q12)
d = lambda g: [sp.diff(g, v) for v in q]
forms = {
 "dlog r1                       [trivial char]": d(sp.log(r1)),
 "dlog r12                      [trivial char]": d(sp.log(r12)),
 "2dlog r1 - 3dlog r2 + 5dlog r12": d(2*sp.log(r1)-3*sp.log(r2)+5*sp.log(r12)),
 "d(r1 (q2.n)/Q2)               [odd in r1 only; exact in O]": d(r1*(q[3]+2*q[4]-q[5])/Q2),
 "d(r1 r12 (q1.q2)/(Q2 Q12))    [odd in r1, r12]": d(r1*r12*(q[0]*q[3]+q[1]*q[4]+q[2]*q[5])/(Q2*Q12)),
 "dlog r1 + d(r1 r2/Q12)        [mixed]": d(sp.log(r1) + r1*r2/Q12),
 "CONTROL not closed: q1.dq1/(r1 r2)": [q[i]/(r1*r2) for i in range(3)] + [sp.Integer(0)]*3,
}
pt = dict(zip(q, [sp.Rational(a) for a in (2, -1, 3, 1, 4, -2)]))
dr = dict(zip(p, [sp.Rational(a) for a in (1, 2, -2, 3, -1, 1)]))      # direction, off the cones
for name, w in forms.items():
    closed = all(sp.simplify(sp.diff(w[i], q[j]) - sp.diff(w[j], q[i])) == 0 for i in range(6) for j in range(i))
    eul = sp.simplify(sum(q[i]*w[i] for i in range(6)))
    line = {q[i]: pt[q[i]] + dr[p[i]]/u for i in range(6)}          # t = 1/u
    g = sum(dr[p[i]]*w[i].subs(line, simultaneous=True) for i in range(6))
    ser = sp.series(sp.simplify(g), u, 0, 3).removeO()
    c1 = sp.nsimplify(sp.simplify(ser.coeff(u, 1))); c0 = sp.simplify(ser.coeff(u, 0))
    eulp = sp.simplify(eul.subs({q[i]: dr[p[i]] for i in range(6)}))
    print(f"{name}\n   closed: {closed};  iota_Eul = {eul};  line: coeff t^0 = {c0}, coeff 1/t = {c1};  (iota_Eul)(p) = {eulp};  match: {sp.simplify(c1-eulp)==0}")
# control: a degree -1 closed form with a pole through the direction: dlog(q1.n) with p1.n = 0
n = (2, 1, 2); w = d(sp.log(q[0]*n[0]+q[1]*n[1]+q[2]*n[2]))
line = {q[i]: pt[q[i]] + dr[p[i]]/u for i in range(6)}
g = sp.simplify(sum(dr[p[i]]*w[i].subs(line, simultaneous=True) for i in range(6)))
print("CONTROL pole through the direction (p1.n = 0): dlog(q1.n): iota_Eul = 1, but pullback to the line =", g, " (no 1/t term: the genericity of p is needed)")
