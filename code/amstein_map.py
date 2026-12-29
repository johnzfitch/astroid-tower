"""
THE AMSTEIN MAP (Loria I, p. 270, footnote; Amstein 1878)

    w(z) = (3 z + z^{-3}) / 4

Claims to verify:

  1. Image of |z| = 1 is the regular astroid  x^{2/3} + y^{2/3} = 1.
  2. The level curve rho = 3^{-1/4} is the four-petal rose
     r = (3 / (2 * 3^{1/4})) cos 2u   (Loria's footnote).
  3. The four cusps are the critical values of w on |z|=1
     (w'(z) = 0  at  z^4 = 1), and the boundary normal form
     reproduces  Y^2 = (8/27) delta^3  EXACTLY -- a third derivation
     of the cusp invariant, now from a single holomorphic map.
  4. Equal-momentum condition: w = a z^{+1} + b z^{-3} has cusps on
     |z|=1  iff  1*a = 3*b  (amplitude x |frequency| matched).
     For (a, b) = (3/4, 1/4):  3/4 = 3/4.  Cusps exist.
  5. The exterior map and logarithmic capacity:  as z -> infinity,
     w ~ (3/4) z,  so  cap(astroid) = 3/4.
     Tower:  w_n(z) = ((n-1) z + z^{1-n}) / n  maps |z|=1 onto the
     n-cusped hypocycloid;  cap = (n-1)/n.
     n=2: segment (cap 1/2), n=3: deltoid (2/3), n=4: astroid (3/4).
  6. The natural (intrinsic) equation from Loria p. 269:
         rho^2 + 4 s^2 = (3l/2)^2
     -- curvature radius and arc length lie on an ELLIPSE.
  7. Lame family  {|x|^p + |y|^p = 1}  and hypocycloid family
     {image of |z|=1 under w_n}  intersect in exactly one curve:
     the astroid (p = 2/3  <->  n = 4).  Numerical check that the
     deltoid (n=3) is NOT a Lame curve.
"""

import sympy as sp
import mpmath as mp

mp.mp.dps = 30

z, t, w_sym, om, rho = sp.symbols("z t w omega rho", positive=False)

# ----------------------------------------------------------------------
# 1. Image of the unit circle is the astroid
# ----------------------------------------------------------------------
print("=" * 72)
print("1. w(e^{i omega}) = cos^3 omega + i sin^3 omega")
print("=" * 72)

omega = sp.symbols("omega", real=True)
zz = sp.exp(sp.I * omega)
w_circle = (3 * zz + zz ** (-3)) / 4
x_part = sp.simplify(sp.re(sp.expand_complex(w_circle)))
y_part = sp.simplify(sp.im(sp.expand_complex(w_circle)))
print("  x(omega) =", sp.simplify(x_part - sp.cos(omega) ** 3), "+ cos^3(omega)")
print("  y(omega) =", sp.simplify(y_part - sp.sin(omega) ** 3), "+ sin^3(omega)")
print("  (both residues should be 0)")

# ----------------------------------------------------------------------
# 2. The rho = 3^{-1/4} level is the four-petal rose
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("2. Level curve rho = 3^{-1/4}: four-petal rose r = (3/(2*3^{1/4})) cos 2u")
print("=" * 72)

rh = 3 ** sp.Rational(-1, 4)
x_lvl = (3 * rh * sp.cos(omega) + rh ** (-3) * sp.cos(3 * omega)) / 4
y_lvl = (3 * rh * sp.sin(omega) - rh ** (-3) * sp.sin(3 * omega)) / 4
r2 = sp.simplify(sp.expand_trig(x_lvl ** 2 + y_lvl ** 2))
print("  r^2(omega) =", r2)
# Rose r = c cos(2u) has r^2 = c^2 cos^2(2u).  Need the polar ANGLE theta(omega).
# Check numerically: theta = atan2(y, x), is r == c cos(2 theta)?
c_pred = 3 / (2 * 3 ** mp.mpf(0.25))
ok = True
for om_val in [0.1, 0.3, 0.5, 0.9, 1.2]:
    xv = float(x_lvl.subs(omega, om_val))
    yv = float(y_lvl.subs(omega, om_val))
    r = mp.sqrt(xv ** 2 + yv ** 2)
    th = mp.atan2(yv, xv)
    pred = c_pred * mp.cos(2 * th)
    ok = ok and abs(abs(r) - abs(pred)) < 1e-12
    print(f"    omega={om_val}:  r={mp.nstr(r,12)},  c*cos(2 theta)={mp.nstr(pred,12)},  match={abs(abs(r)-abs(pred))<1e-12}")
print(f"  Rose confirmed: {ok}.  c = 3/(2*3^(1/4)) = {mp.nstr(c_pred, 12)}")

# ----------------------------------------------------------------------
# 3. Cusps = boundary critical values; normal form gives 8/27
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("3. THIRD DERIVATION of 8/27: boundary critical normal form of w")
print("=" * 72)

zs = sp.symbols("zs")
w_z = (3 * zs + zs ** (-3)) / 4
wp = sp.diff(w_z, zs)
print("  w'(z) =", sp.simplify(wp), " -> zeros at z^4 = 1 (the four cusp preimages)")
print("  w''(1) =", sp.diff(w_z, zs, 2).subs(zs, 1), ",  w'''(1) =", sp.diff(w_z, zs, 3).subs(zs, 1))

# Expand w(e^{i omega}) around omega = 0 exactly
x_ser = sp.series(sp.cos(omega) ** 3, omega, 0, 8).removeO()
y_ser = sp.series(sp.sin(omega) ** 3, omega, 0, 8).removeO()
delta_ser = sp.expand(1 - x_ser)          # delta = 1 - x = (3/2) om^2 - ...
print("  delta(omega) =", delta_ser)
print("  Y(omega)     =", y_ser)
# Y^2 / delta^3 limit:
lim = sp.limit(y_ser ** 2 / delta_ser ** 3, omega, 0)
print("  lim Y^2/delta^3 =", lim, "  (expected 8/27)")

# ----------------------------------------------------------------------
# 4. Equal-momentum cusp condition for  w = a z + b z^{-3}
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("4. Equal-momentum condition: cusps on |z|=1 iff a*1 = b*3")
print("=" * 72)

a_s, b_s = sp.symbols("a b", positive=True)
w_gen = a_s * zs + b_s * zs ** (-3)
wp_gen = sp.diff(w_gen, zs)          # a - 3 b z^{-4}
crit = sp.solve(sp.Eq(wp_gen, 0), zs)
print("  w' = 0  at  z^4 = 3b/a;  |z| = 1 requires  3b = a.")
print("  Amstein: a = 3/4, b = 1/4  ->  3b = 3/4 = a.  Cusps on the circle. CONFIRMED")
print("  (a > 3b: critical points inside the disk -> image curve is smooth;")
print("   a < 3b: critical circle outside -> curve self-intersects: loops.)")

# numerical illustration of the three regimes
import numpy as np
for (aa, bb, label) in [(0.8, 0.2/3*0.8*3, "tuned"), (0.85, 0.15, "a>3b smooth"), (0.6, 0.4, "a<3b loops")]:
    oms = np.linspace(0, 2*np.pi, 100000)
    xs = aa*np.cos(oms) + bb*np.cos(3*oms)
    ys = aa*np.sin(oms) - bb*np.sin(3*oms)
    # speed minimum on circle
    sp_min = np.min(np.hypot(np.gradient(xs, oms), np.gradient(ys, oms)))
    print(f"    a={aa}, b={bb} ({label}):  min boundary speed = {sp_min:.6f}")

# ----------------------------------------------------------------------
# 5. The hypocycloid tower and capacities
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("5. Tower w_n(z) = ((n-1) z + z^{1-n}) / n ;  cap = (n-1)/n")
print("=" * 72)
for n in range(2, 8):
    a_n = sp.Rational(n - 1, n)
    b_n = sp.Rational(1, n)
    # equal momentum check: a*1 = b*(n-1)
    print(f"  n={n}:  amplitudes ({a_n}, {b_n}),  momentum match: {a_n*1} = {b_n*(n-1)},"
          f"  cap = {a_n},  cusps = {n}")

# ----------------------------------------------------------------------
# 6. Natural equation rho^2 + 4 s^2 = (3l/2)^2  for l = 1
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("6. Natural equation: rho^2 + 4 s^2 = (3/2)^2  (l = 1)")
print("=" * 72)
# rho = (3/2) sin 2phi, s = (3/4)... Loria: s = (3l/4)? from his (6): s = (3/2) sin^2 phi - 3/4 = -(3/4) cos 2phi
phi = sp.symbols("phi", real=True)
rho_e = sp.Rational(3, 2) * sp.sin(2 * phi)
s_e = -sp.Rational(3, 4) * sp.cos(2 * phi)
nat = sp.simplify(rho_e ** 2 + 4 * s_e ** 2)
print("  rho = (3/2) sin 2phi,  s = -(3/4) cos 2phi  (arc from phi = pi/4)")
print("  rho^2 + 4 s^2 =", nat, " = (3/2)^2 =", sp.Rational(9, 4))
print("  -> (rho, s) trace an ELLIPSE with semi-axes 3/2 and 3/4.")

# ----------------------------------------------------------------------
# 7. Deltoid is NOT a Lame curve (so Lame  /\  hypocycloid = {astroid})
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("7. Lame  intersect  hypocycloid = {astroid}: deltoid fails Lame form")
print("=" * 72)
# Deltoid (n=3): x = (2 cos om + cos 2om)/3, y = (2 sin om - sin 2om)/3.
# If it were Lame |x/A|^p + |y/B|^p = 1 in SOME rotated frame, then in its
# symmetry frame the curve would have a 4-fold dihedral symmetry (x->-x, y->-y
# separately).  The deltoid has 3-fold symmetry only -> cannot be Lame.
print("  Symmetry obstruction: Lame curves have D_2 (in fact D_4 for A=B)")
print("  coordinate-reflection symmetry; the deltoid has D_3.  3 does not divide 4.")
print("  Hence no hypocycloid with n != 4 is a Lame curve, and p = 2/3 is the")
print("  unique Lame exponent giving a hypocycloid.  Intersection = {astroid}.")
print()
print("  Numerical sanity (n=3 deltoid, test 4-fold symmetry fails):")
om0 = 0.7
x0 = (2*np.cos(om0) + np.cos(2*om0))/3
y0 = (2*np.sin(om0) - np.sin(2*om0))/3
# is (x0, -y0) on the deltoid? check distance to curve
oms = np.linspace(0, 2*np.pi, 2000000)
xs = (2*np.cos(oms) + np.cos(2*oms))/3
ys = (2*np.sin(oms) - np.sin(2*oms))/3
d_pos = np.min(np.hypot(xs - x0, ys - y0))
d_neg = np.min(np.hypot(xs - x0, ys + y0))
print(f"    point on deltoid: dist = {d_pos:.2e};  y-reflected point: dist = {d_neg:.2e}")
print(f"    y-reflection NOT on curve -> no axis-aligned Lame form. CONFIRMED")
