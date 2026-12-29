"""
Verify Zack's three key claims in the corrected bridge proof:

  1. The cleaner derivation of the implicit sextic:
        F(X,Y) = (1 - X^2 - Y^2)^3 - 27 X^2 Y^2 = 0
     via the identity  (u^2+v^2)^3 - u^6 - v^6 = 3 u^2 v^2 (u^2+v^2).

  2. The astroid local invariant  Y^2 = (8/27) delta^3 + (4/27) delta^4 + ...

  3. The Mordell J_+(b, t) Taylor expansion in b at b = 0:
        J_+ = 1/(2 sqrt t)  -  b/(2t)  +  pi b^2 / (8 t^{3/2})
              -  pi b^3 / (12 t^2)  +  pi^2 b^4 / (64 t^{5/2})  +  O(b^5)

  The third claim is the load-bearing fact for the proposition:  J_+
  carries pi and t in its coefficients, so no universal rational 8/27.
"""

import sympy as sp

u, v, X_, Y_, b, t, delta = sp.symbols("u v X Y b t delta", positive=True)

print("=" * 70)
print("Claim 1.  The implicit sextic via the cleaner algebraic identity")
print("=" * 70)

# Verify (u^2+v^2)^3 - u^6 - v^6 = 3 u^2 v^2 (u^2+v^2)
LHS = sp.expand((u**2 + v**2) ** 3 - u**6 - v**6)
RHS = sp.expand(3 * u**2 * v**2 * (u**2 + v**2))
print(f"(u^2+v^2)^3 - u^6 - v^6           = {LHS}")
print(f"3 u^2 v^2 (u^2 + v^2)             = {RHS}")
print(f"Equal? {sp.simplify(LHS - RHS) == 0}")
print()

# So on u^2+v^2=1:  1 - X^2 - Y^2 = 3 u^2 v^2.
# Cubing:  (1 - X^2 - Y^2)^3 = 27 u^6 v^6 = 27 X^2 Y^2.  Done.
print("On the unit circle u^2+v^2=1, this gives  1 - X^2 - Y^2 = 3 u^2 v^2.")
print("Cubing:  (1 - X^2 - Y^2)^3 = 27 X^2 Y^2.")
print()

# Spot-check on the parametric astroid point at t=pi/6
theta = sp.pi / 6
u_val = sp.cos(theta)
v_val = sp.sin(theta)
X_val = u_val**3
Y_val = v_val**3
F_check = sp.simplify((1 - X_val**2 - Y_val**2) ** 3 - 27 * X_val**2 * Y_val**2)
print(f"Spot check at theta = pi/6:  F = {F_check}   (expected 0)")


print()
print("=" * 70)
print("Claim 2.  Cusp invariant Y^2 = (8/27) delta^3 + (4/27) delta^4 + O(delta^5)")
print("=" * 70)

# Use the closed form  v^2 = 1 - (1 - delta)^(2/3)
v_squared = 1 - (1 - delta) ** sp.Rational(2, 3)
Y_squared = sp.series(v_squared**3, delta, 0, 6).removeO()
Y_squared = sp.expand(Y_squared)
print(f"Y^2 as series in delta:")
for term in sorted(sp.Add.make_args(Y_squared), key=lambda t: sp.Poly(t, delta).total_degree() if not t.is_constant() else 0):
    print(f"   {term}")
print()
print(f"Leading coefficient = 8/27?  {sp.Poly(Y_squared, delta).coeff_monomial(delta**3) == sp.Rational(8, 27)}")
print(f"delta^4 coefficient = 4/27?  {sp.Poly(Y_squared, delta).coeff_monomial(delta**4) == sp.Rational(4, 27)}")


print()
print("=" * 70)
print("Claim 3.  J_+ Taylor expansion in b carries pi and t")
print("=" * 70)

# J_+(b, t) = (1/(2 sqrt t)) exp(pi b^2 / (4t)) erfc(b sqrt(pi) / (2 sqrt t))
J = sp.Rational(1, 2) / sp.sqrt(t) * sp.exp(sp.pi * b**2 / (4 * t)) * sp.erfc(b * sp.sqrt(sp.pi) / (2 * sp.sqrt(t)))

# Taylor in b
J_series = sp.series(J, b, 0, 6).removeO()
J_series = sp.expand(J_series)
print(f"J_+(b, t) =")
for term in sorted(sp.Add.make_args(J_series), key=lambda t: sp.Poly(t, b).total_degree() if not t.is_constant() else 0):
    print(f"   {term}")

print()
print("Coefficient-by-coefficient check against Zack's formula:")
predictions = {
    0: 1 / (2 * sp.sqrt(t)),
    1: -1 / (2 * t),
    2: sp.pi / (8 * t ** sp.Rational(3, 2)),
    3: -sp.pi / (12 * t**2),
    4: sp.pi**2 / (64 * t ** sp.Rational(5, 2)),
}
J_poly = sp.Poly(J_series, b)
for k, predicted in predictions.items():
    actual = J_poly.coeff_monomial(b**k) if k > 0 else J_series.subs(b, 0)
    diff = sp.simplify(actual - predicted)
    print(f"   b^{k}:  predicted = {predicted}")
    print(f"         actual    = {sp.simplify(actual)}")
    print(f"         match? {diff == 0}")
    print()


print("=" * 70)
print("The categorical distinction in one observation:")
print("=" * 70)
print("""
Y^2(delta) is a Puiseux series with RATIONAL coefficients:
  Y^2 = (8/27) delta^3 + (4/27) delta^4 + (22/243) delta^5 + ...
  No pi, no t, no transcendental constants.

J_+(b, t) is a Taylor series in b with TRANSCENDENTAL coefficients:
  J_+ = 1/(2 sqrt t) - b/(2t) + pi b^2/(8 t^{3/2}) - pi b^3/(12 t^2) + ...
  Every coefficient past the linear term carries a pi or pi^2.

A rational number on the algebraic side cannot equal a coefficient on the
analytic side without an explicit transcendence-eliminating projection.
""")
