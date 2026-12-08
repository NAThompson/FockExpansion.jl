"""A local differential representative of parity on each fixed L sector."""
import sympy as s
q=s.symbols('q0:6');q1=s.Matrix(q[:3]);q2=s.Matrix(q[3:]);n=q1.cross(q2)
vel=list(n.cross(q1))+list(n.cross(q2));nn=s.expand(n.dot(n))
def B(f):return s.expand(sum(v*s.diff(f,x) for v,x in zip(vel,q)))
for f in (q1.dot(q1),q2.dot(q2),q1.dot(q2),nn):assert B(f)==0
assert all(B(z)==0 for z in n)
for z in list(q1)+list(q2):assert s.expand(B(B(z))+nn*z)==0
print('B annihilates triangle invariants, n and n^2; B^2 q_i = -n^2 q_i PASS')
print('L=1: P = 1 + 2 B^2/n^2 is -1 on Po and +1 on Pe, for arbitrary triangle coefficients.')
t=s.Symbol('t')
for L in range(5):
    P=s.interpolate([(m*m,s.Integer(-1)**m) for m in range(L+1)],t)
    assert all(P.subs(t,m*m)==s.Integer(-1)**m for m in range(-L,L+1))
    print('L',L,'P_L(K) =',s.factor(P),'K=-B^2/n^2')
