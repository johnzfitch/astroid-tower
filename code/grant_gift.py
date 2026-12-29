"""
THE PACKAGE FOR GRANT
=====================

Grant's formula:    V_ball(n) = pi^{n/2} / (n/2)!

This is the k = 0 member of an infinite discrete family.  For each integer
k = 0, 1, 2, 3, ... define the Lame body with exponent  p_k = 2/(2k+1):

    L_n^{(k)}  =  { x in R^n :  |x_1|^{p_k} + ... + |x_n|^{p_k}  <=  1 }.

Then:
   k = 0:  p = 2     -> ball       (smooth)
   k = 1:  p = 2/3   -> astroid    (4 cusps in 2D)
   k = 2:  p = 2/5   -> super-astroid
   k = 3:  p = 2/7   -> hyper-astroid
   ...

Volume formula (DERIVED, not guessed):

    V_n^{(k)}  =  ((2k+1)!! / 2^k)^n  *  pi^{n/2}  /  ((2k+1) n / 2)!

This has Grant's exact shape  (rational coeff)^n * pi^{n/2} / (factorial),
just with the Gamma argument scaled by (2k+1) instead of 1.

The ball is the UNIQUE smooth member.  Every other k has cusps.

The knight's move recurrence generalizes too:

    V_n^{(k)} / V_{n-2}^{(k)}  =  ((2k+1)!! / 2^k)^2 * pi  /  prod_{j=0}^{2k} ((2k+1)n/2 - j)

so each step up in k adds 2 more factors to the denominator.
Grant's knight's move has 1 factor.  Astroid has 3.  Super-astroid has 5.

We verify all of this with exact rational arithmetic.
"""

import sympy as sp
import mpmath as mp

mp.mp.dps = 30
n, k = sp.symbols("n k", positive=True, integer=True)


# --------------------------------------------------------------------------
# 1.  The coefficient a_k = (2k+1)!! / 2^k
# --------------------------------------------------------------------------
def double_factorial_odd(m):
    """(2m+1)!!"""
    result = sp.Integer(1)
    for j in range(m + 1):
        result *= 2 * j + 1
    return result


def a(k_val):
    """a_k = (2k+1)!! / 2^k"""
    return sp.Rational(double_factorial_odd(k_val), 2 ** k_val)


print("=" * 78)
print("The coefficients  a_k = (2k+1)!! / 2^k")
print("=" * 78)
for kv in range(6):
    print(f"  k = {kv}:  a_{kv} = {a(kv)}   (= {sp.simplify(a(kv))})")


# --------------------------------------------------------------------------
# 2.  The volume formula at integer (n, k)
# --------------------------------------------------------------------------
def V_exact(n_val, k_val):
    """V_n^{(k)} = a_k^n * pi^{n/2} / Gamma((2k+1)n/2 + 1).

    Returns sympy expression in pi."""
    ak = a(k_val)
    return ak ** n_val * sp.pi ** sp.Rational(n_val, 2) / sp.gamma(sp.Rational((2 * k_val + 1) * n_val, 2) + 1)


print()
print("=" * 78)
print("Volumes V_n^{(k)} for small n and k -- exact symbolic forms")
print("=" * 78)
print()
header = f"{'n':>4}  " + "  ".join(f"k={kv}" for kv in range(4))
print(header)
print("-" * 78)

for nv in range(1, 9):
    row = [f"{nv:>4}"]
    for kv in range(4):
        v = V_exact(nv, kv)
        row.append(str(v))
    # print each value
    print(f"n = {nv}:")
    for kv in range(4):
        v = sp.simplify(V_exact(nv, kv))
        print(f"    k = {kv}:  V = {v}")
    print()


# --------------------------------------------------------------------------
# 3.  Verify the ball case (k=0) matches Grant's formula
# --------------------------------------------------------------------------
print("=" * 78)
print("Sanity check: k = 0 gives Grant's formula")
print("=" * 78)
for nv in [2, 4, 6, 100]:
    v = V_exact(nv, 0)
    grant = sp.pi ** sp.Rational(nv, 2) / sp.gamma(sp.Rational(nv, 2) + 1)
    diff = sp.simplify(v - grant)
    print(f"  n = {nv}:  V_n^{{(0)}} = {v},  Grant's pi^{nv//2}/(({nv}/2)!) = {grant},  diff = {diff}")


# --------------------------------------------------------------------------
# 4.  The astroid case (k=1)
# --------------------------------------------------------------------------
print()
print("=" * 78)
print("Astroid case (k = 1):  the cubic-cover body")
print("=" * 78)
for nv in [2, 4, 6]:
    v = sp.simplify(V_exact(nv, 1))
    expected_2d = sp.pi * sp.Rational(3, 8) if nv == 2 else None
    print(f"  n = {nv}:  V_n^{{(1)}} = {v}")
print()
print(f"  V_2^{{(1)}} should be 3 pi / 8 (classical astroid area). Match: {sp.simplify(V_exact(2, 1) - 3*sp.pi/8) == 0}")


# --------------------------------------------------------------------------
# 5.  The astroid/ball ratio is rational at every integer n
# --------------------------------------------------------------------------
print()
print("=" * 78)
print("The astroid / ball ratio is RATIONAL at every integer n")
print("(both have pi^{n/2}, so it cancels)")
print("=" * 78)

print()
print(f"{'n':>4}  {'V_n^(1) / V_n^(0)':>40}  {'simplified':>20}")
for nv in range(1, 9):
    ratio = sp.simplify(V_exact(nv, 1) / V_exact(nv, 0))
    print(f"{nv:>4}  {str(ratio):>40}  {str(sp.nsimplify(ratio)):>20}")


# --------------------------------------------------------------------------
# 6.  The knight's move recurrence
# --------------------------------------------------------------------------
print()
print("=" * 78)
print("Knight's move:  V_n^{(k)} / V_{n-2}^{(k)} has 2k+1 factors in denominator")
print("=" * 78)
print()
print("At n = 8 (so the recurrence is well-defined):")
print()

for kv in range(4):
    nv = 8
    ratio = sp.simplify(V_exact(nv, kv) / V_exact(nv - 2, kv))
    print(f"  k = {kv} (p = 2/{2*kv+1}):  V_8 / V_6 = {ratio}")


# --------------------------------------------------------------------------
# 7.  Smoothness of the boundary: k=0 is unique
# --------------------------------------------------------------------------
print()
print("=" * 78)
print("Boundary smoothness in 2D:  k = 0 is the unique smooth member")
print("=" * 78)
print(
    """
The 2D L^p curve  |x|^p + |y|^p = 1  has these local behaviours near the
axis intersection (1, 0):

   p = 2 (k=0, ball):    smooth disk, no cusp
   p = 2/3 (k=1, astroid): cusp with y^2 ~ (8/27) (1-x)^3   [Puiseux exp 3/2]
   p = 2/5 (k=2):        cusp with y^2 ~ (2/5)^5 (1-x)^5    [Puiseux exp 5/2]
   p = 2/7 (k=3):        cusp with y^2 ~ (2/7)^7 (1-x)^7    [Puiseux exp 7/2]
   ...
   p = 2/(2k+1):         cusp with y^2 ~ (2/(2k+1))^(2k+1) (1-x)^(2k+1)
                         [Puiseux exp (2k+1)/2]

The Puiseux exponent at the cusp is exactly (2k+1)/2.  This matches the
Gamma argument scaling (2k+1)n/2 in the volume formula.

That correspondence is the unifying statement:

    Puiseux exponent at cusp = Gamma scaling in volume formula = (2k+1)/2.

The integer 2k+1 is THE invariant of the family.
"""
)


# --------------------------------------------------------------------------
# 8.  Numerical demonstration: which bodies even exist in high dimensions?
# --------------------------------------------------------------------------
print("=" * 78)
print("Numerical: V_n^{(k)} at n = 100 for each k")
print("=" * 78)

print(f"\n{'k':>4}  {'2k+1':>6}  {'V_100^{(k)}':>30}  {'log10(V/V_cube)':>20}")
print("-" * 70)
for kv in range(8):
    nv = 100
    ak_num = float(a(kv))
    log_v = nv * mp.log10(ak_num) + nv/2 * mp.log10(mp.pi) - float(mp.log10(mp.gamma((2*kv+1)*nv/2 + 1)))
    log_v_over_cube = log_v - nv * mp.log10(2)
    print(f"{kv:>4}  {2*kv+1:>6}  {f'~10^{float(log_v):.0f}':>30}  {float(log_v_over_cube):>20.1f}")


print()
print("=" * 78)
print("THE PUNCHLINE FOR GRANT")
print("=" * 78)
print(
    r"""
Grant's beautiful formula

    V_ball(n)  =  pi^{n/2} / (n/2)!

extends to a discrete infinite family parameterized by  k = 0, 1, 2, 3, ...

    V_n^{(k)}  =  a_k^n  *  pi^{n/2}  /  ((2k+1)n/2)!,
                 where  a_k = (2k+1)!! / 2^k.

  k = 0:  ball,            a_0 = 1.            V = pi^{n/2} / (n/2)!
  k = 1:  astroid,         a_1 = 3/2.          V = (3/2)^n pi^{n/2} / (3n/2)!
  k = 2:  super-astroid,   a_2 = 15/4.         V = (15/4)^n pi^{n/2} / (5n/2)!
  k = 3:  hyper-astroid,   a_3 = 105/8.        V = (105/8)^n pi^{n/2} / (7n/2)!

The integer  2k+1  controls everything:
  - The Gamma argument is multiplied by (2k+1).
  - The knight's move recurrence has (2k+1) factors in its denominator.
  - The Puiseux exponent at each cusp is (2k+1)/2.
  - The boundary smoothness fails for k >= 1.

The ball  k = 0  is the UNIQUE smooth case.

Grant's formula is the simplest member of an infinite tower of beautiful
formulas, each governed by the next odd integer 1, 3, 5, 7, 9, ...
The whole tower lives inside the one master expression

    V_n^{(k)}  =  ((2k+1)!! / 2^k)^n  *  pi^{n/2}  /  ((2k+1)n/2)!.
"""
)
