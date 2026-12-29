"""
THE ZOOMED-OUT PICTURE
======================

Grant's formula:  V_ball(n) = pi^{n/2} / Gamma(n/2 + 1).
                  Ratio to cube: V_ball / 2^n.

The astroid body is the Lame body  |x_1|^{2/3} + ... + |x_n|^{2/3} <= 1.
Its volume has a PARALLEL Gamma formula:

    V_astroid(n) = (2 Gamma(5/2))^n / Gamma(3n/2 + 1)
                 = ((3/2) sqrt(pi))^n / Gamma(3n/2 + 1).

Same structure as Grant's.  The cubic cover replaces n/2 with 3n/2 in the
Gamma argument.  That tripling is why corners dominate faster than the
ball suggests.

Containment:   astroid body  C  ball  C  cube.
Volume hierarchy:  astroid << ball << cube  in high dimensions.
"""

import mpmath as mp
import sympy as sp

mp.mp.dps = 30

# Lame body volume formula:
# V_n^{(p)} = (2 Gamma(1 + 1/p))^n / Gamma(1 + n/p)
#
# Ball:     p = 2,   1/p = 1/2,  Gamma(3/2) = sqrt(pi)/2.
#           V = (2 * sqrt(pi)/2)^n / Gamma(n/2 + 1) = (sqrt(pi))^n / Gamma(n/2+1).
#
#           Wait: (2 * Gamma(1 + 1/2))^n = (2 * Gamma(3/2))^n = (2 * sqrt(pi)/2)^n = (sqrt(pi))^n.
#           Gamma(1 + n/2) = Gamma(n/2 + 1).
#           So V_ball = (sqrt(pi))^n / Gamma(n/2 + 1).  Matches Grant.
#
# Astroid:  p = 2/3, 1/p = 3/2,  Gamma(1 + 3/2) = Gamma(5/2) = 3 sqrt(pi)/4.
#           V = (2 * 3 sqrt(pi)/4)^n / Gamma(3n/2 + 1) = ((3/2) sqrt(pi))^n / Gamma(3n/2 + 1).

def V_ball(n):
    return mp.power(mp.sqrt(mp.pi), n) / mp.gamma(n / 2 + 1)

def V_astroid(n):
    return mp.power(mp.mpf("1.5") * mp.sqrt(mp.pi), n) / mp.gamma(mp.mpf("1.5") * n + 1)

def V_cube(n):
    return mp.power(2, n)

print("=" * 90)
print("THREE VOLUME FORMULAS — the zoomed-out picture")
print("=" * 90)
print()
print("Ball:      V_ball(n)    = (sqrt pi)^n / Gamma(n/2 + 1)          [Grant's formula]")
print("Astroid:   V_astroid(n) = ((3/2) sqrt pi)^n / Gamma(3n/2 + 1)   [cubic cover tripling]")
print("Cube:      V_cube(n)    = 2^n")
print()
print(f"{'n':>4}  {'V_ball':>16}  {'V_astroid':>16}  {'V_cube':>16}  {'ball/cube':>14}  {'astroid/cube':>14}  {'astroid/ball':>14}")
print("-" * 102)

for n in [1, 2, 3, 4, 5, 6, 8, 10, 20, 50, 100]:
    vb = V_ball(n)
    va = V_astroid(n)
    vc = V_cube(n)
    print(f"{n:>4}  {float(vb):>16.6e}  {float(va):>16.6e}  {float(vc):>16.0f}  "
          f"{float(vb/vc):>14.6e}  {float(va/vc):>14.6e}  {float(va/vb):>14.6e}")


print()
print("=" * 90)
print("THE PUNCHLINE")
print("=" * 90)
print("""
Grant showed:   ball / cube  =  pi^{n/2} / (n/2)!   --> 0  as  n --> infinity.

The astroid adds a SECOND ratio:

    astroid / cube  =  ((3/2) sqrt pi)^n / (3n/2)!   --> 0  MUCH FASTER.

Why faster?  The Gamma argument is TRIPLED: (3n/2)! vs (n/2)!.

That tripling comes from the cubic cover:  the map (u_1, ..., u_n) -> (u_1^3, ..., u_n^3)
replaces the exponent 2 (ball) with 2/3 (astroid) in the Lame norm, and the
inverse exponent 3/2 appears in the Gamma argument as  n * (3/2)  =  3n/2.

So the hierarchy is:

    astroid body  <<  ball  <<  cube

and the RATIO  astroid / ball  measures how much "extra corner" there is
beyond what the ball already tells you:
""")

print(f"{'n':>4}  {'astroid/ball':>16}  {'interpretation':>50}")
print("-" * 76)
for n in [2, 3, 5, 10, 20, 50, 100]:
    ratio = float(V_astroid(n) / V_ball(n))
    pct = ratio * 100
    print(f"{n:>4}  {ratio:>16.8f}  astroid is {pct:.4f}% of ball")


print()
print("=" * 90)
print("VERIFICATION: n = 2 astroid area = 3 pi / 8")
print("=" * 90)
va2 = V_astroid(2)
exact = 3 * mp.pi / 8
print(f"V_astroid(2)      = {mp.nstr(va2, 20)}")
print(f"3 pi / 8          = {mp.nstr(exact, 20)}")
print(f"Match: {abs(va2 - exact) < 1e-25}")

print()
print("VERIFICATION: n = 100, Grant's pi^50 / 50!")
vb100 = V_ball(100)
grant = mp.power(mp.pi, 50) / mp.factorial(50)
print(f"V_ball(100)       = {mp.nstr(vb100, 15)}")
print(f"pi^50 / 50!       = {mp.nstr(grant, 15)}")
print(f"Match: {abs(vb100 - grant) < 1e-20}")

print()
print("=" * 90)
print("THE FORMULA WORTH SHARING")
print("=" * 90)
print("""
Grant's formula says:

    V_ball(n)  =  pi^{n/2} / (n/2)!

The companion formula for the astroid body (= the region NOT in any corner) is:

    V_astroid(n)  =  ((3/2) sqrt pi)^n / (3n/2)!

SAME structure.  The "3/2" appears because:
  - The ball uses L^2 norm (exponent 2).
  - The astroid uses L^{2/3} norm (exponent 2/3).
  - The Gamma argument is  n / p  where p is the Lame exponent.
  - For ball:  n / 2.   For astroid:  n / (2/3) = 3n/2.

So the cubic cover TRIPLES the Gamma argument.  That tripling is why
corners dominate even faster than the shrinking ball suggests.

General Lame body with exponent p:

    V_Lame(n, p)  =  (2 Gamma(1 + 1/p))^n / Gamma(n/p + 1)

This is a one-parameter family interpolating between:
    p = 1:    cross-polytope (diamond)
    p = 2:    ball (Grant's formula)
    p = 2/3:  astroid body
    p -> inf: cube

Each gives a different "shell" measuring distance from the corners.
""")
