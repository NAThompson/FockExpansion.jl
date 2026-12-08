# Exact first order and polynomial second-order pieces

All five first-order corrections have closed algebraic formulas. Every pure Coulomb square, the nuclear cross term at λ=0, and the energy term also admit log-free polynomial-distance second-order corrections. These are particular choices, with no claim to the global spherical orthogonality gauge.

Write x=q1, y=q2, A=x², B=y², t=x·y, a=√A, b=√B, d=|x−y| and R²=A+B. Corrections satisfy Δf1=2Vh and Δf2=2Vf1−2Eh.

## First order

| h | f1=Φ¹h |
|---|---|
| 1 | −Z1 a−Z2 b+λd/2 |
| t | −(Z1 a+Z2 b)t/2+λd(A+B+10t)/24 |
| A−B | −Z1 a(2A/3−B)−Z2 b(A−2B/3)+λd(A−B)/4 |
| x_i | −(Z1 a/2+Z2 b)x_i+λd(3x_i+y_i)/8 |
| y_i | −(Z1 a+Z2 b/2)y_i+λd(x_i+3y_i)/8 |

Proof and reusable formula: choose orthonormal Jacobi coordinates (u,v) such that a Coulomb term is c/|u|. For nuclei (u,v,c)=(x,y,−Z1) or (y,x,−Z2); for the pair u=(x−y)/√2, v=(x+y)/√2, c=λ/√2. Decompose the degree ≤2 harmonic polynomial into its u degrees h=h0+h1+h2 and write Δu h2=6β, so Δv h0=−6β. Then

f1[c]=c[ r(h0+h1/2+h2/3)+βr³/3 ], r=|u|.

This follows from Δ(rhk)=2(k+1)hk/r+rΔhk and Δr³=12r. Sum over the three Coulomb terms.

## Second-order polynomial pieces

The coefficient of E is −R²h/[2(n+3)], for h harmonic of degree n. The coefficient of the square c² of any single orthonormal-coordinate Coulomb coupling is

f2[c²]/c² = r²(h0/3+h1/10+h2/21)+5βr⁴/42.

It solves Δf2[c²]=2(c/r)f1[c]. Thus the λ² contribution follows by the Jacobi substitution above, with no integration or resonance inversion. Explicit coefficients (couplings removed) are:

| h | Z1² | Z2² | λ² | Z1Z2 |
|---|---|---|---|---|
| 1 | A/3 | B/3 | d²/12 | ab |
| t | At/10 | Bt/10 | d²(A+B+6t)/96 | abt/4 |
| A−B | A²/6−AB/3 | AB/3−B²/6 | d²(A−B)/40 | 2ab(A−B)/3 |
| x_i | Ax_i/10 | Bx_i/3 | d²(13x_i+7y_i)/240 | abx_i/2 |
| y_i | Ay_i/3 | By_i/10 | d²(7x_i+13y_i)/240 | aby_i/2 |

In particular, λ=0 has a complete log-free Φ² obtained by adding these nuclear terms and the energy term. No claim here is made about the mixed Z1λ and Z2λ terms, which are the remaining difficult ones.

## Checks and regularity

`first_order.py` uses the exact invariant-coordinate Laplacian

L=6(∂A+∂B)+4A∂AA+4B∂BB+(A+B)∂tt+4t(∂At+∂Bt).

For a vector component x_i F+y_i G, its two coefficient Laplacians are LF+4FA+2Gt and LG+4GB+2Ft. SymPy proves every first-order residual vanishes and every displayed second-order table entry and energy term satisfies its coefficient equation, for all five seeds. The script prints two PASS lines; its final line is: `PASS: all pair squares, all vector squares, all vector E terms; full displayed table verified.`

These algebraic expressions are continuous through each binary collision and smooth off the collision sets, with Coulomb cusps (bounded local first derivatives). Their Laplacians hold distributionally as well as pointwise away from collisions; |u| and its polynomial multiples introduce no delta mass in three transverse dimensions. Adding a regular homogeneous harmonic polynomial of degree n+1 or n+2 changes the respective gauge. The table selects convenient particular solutions and does not impose zero harmonic projection.
