"""
DISCOVERY DUMP: the Lame family V_n(p) = (2 Gamma(1+1/p))^n / Gamma(n/p+1)

Grant derived the p=2 case via the knight's move:  V_n = (2 pi / n) V_{n-2}.

What does the knight's move look like for OTHER p?
Where does each body PEAK in dimension?
What's the simple intuition for WHY smaller p gives faster collapse?

Full tables.  Let the data talk.
"""

import mpmath as mp
mp.mp.dps = 30


def V(n, p):
    """Volume of the n-dimensional Lame body |x_1|^p + ... + |x_n|^p <= 1."""
    return mp.power(2 * mp.gamma(1 + 1/p), n) / mp.gamma(n/p + 1)


def knight_ratio(n, p):
    """V_n(p) / V_{n-2}(p) — the knight's move factor."""
    if n < 2:
        return None
    return V(n, p) / V(n - 2, p)


# ============================================================================
# 1.  The knight's move factor  V_n / V_{n-2}  across p and n
# ============================================================================
print("=" * 90)
print("1.  KNIGHT'S MOVE FACTOR:  V_n(p) / V_{n-2}(p)")
print("    Ball (p=2): this is 2 pi / n.  What is it for other p?")
print("=" * 90)
print()

ps = [0.5, 2/3, 1.0, 1.5, 2.0, 3.0, 4.0]
header = f"{'n':>4}  " + "  ".join(f"p={p:.2f}" for p in ps)
print(header)
print("-" * len(header.expandtabs()))

for n in range(2, 21):
    row = f"{n:>4}  "
    for p in ps:
        kr = knight_ratio(n, p)
        row += f"  {float(kr):>7.4f}"
    print(row)


# ============================================================================
# 2.  Where does volume PEAK?
# ============================================================================
print()
print("=" * 90)
print("2.  PEAK DIMENSION: the n where V_n(p) is largest")
print("    Ball peaks near n=5 (where 2 pi/n crosses 1).")
print("    What about other p?")
print("=" * 90)
print()

for p in [0.5, 2/3, 0.8, 1.0, 1.5, 2.0, 3.0, 4.0, 10.0]:
    vols = [(n, float(V(n, p))) for n in range(1, 30)]
    peak_n, peak_v = max(vols, key=lambda x: x[1])
    # Also find where knight ratio crosses 1
    cross_n = None
    for n in range(3, 30):
        kr = float(knight_ratio(n, p))
        if kr < 1:
            cross_n = n
            break
    print(f"  p = {p:>5.2f}:  peak at n = {peak_n:>2},  V_peak = {peak_v:.6f},  "
          f"knight < 1 first at n = {cross_n}")


# ============================================================================
# 3.  The PENALTY interpretation
# ============================================================================
print()
print("=" * 90)
print("3.  THE PENALTY: |x|^p for various p and |x| in [0, 1]")
print("    Small p penalizes small |x| MORE.  That's why astroid is smaller than ball.")
print("=" * 90)
print()

print(f"{'|x|':>6}  {'|x|^{2/3}':>10}  {'|x|^1':>10}  {'|x|^2':>10}  {'|x|^4':>10}")
print("-" * 52)
for xval in [0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0]:
    vals = [xval ** (2/3), xval ** 1, xval ** 2, xval ** 4]
    print(f"{xval:>6.2f}  " + "  ".join(f"{v:>10.6f}" for v in vals))

print()
print("""
Read this table column by column.  For |x| = 0.1:
  - L^{2/3} (astroid): penalty = 0.215   (big! almost 1/5 of the budget used)
  - L^2 (ball):        penalty = 0.010   (tiny)
  - L^4:               penalty = 0.0001  (negligible)

So the astroid says: "even a LITTLE bit of coordinate usage costs you."
The ball says: "small coordinates are nearly free."

This is WHY the astroid body is smaller: it's STINGY with budget.
A point with many small nonzero coordinates (= near a corner of the cube)
blows through the astroid's budget immediately, but barely registers on
the ball's budget.
""")


# ============================================================================
# 4.  The MEAN PENALTY per coordinate
# ============================================================================
print("=" * 90)
print("4.  EXPECTED PENALTY:  E[|X|^p]  for X uniform on [-1, 1]")
print("    = 1/(p+1).  This is the 'average cost per dimension.'")
print("=" * 90)
print()
print(f"{'p':>6}  {'E[|X|^p] = 1/(p+1)':>20}  {'n where sum hits 1':>20}  {'interpretation':>30}")
print("-" * 80)
for p in [0.5, 2/3, 1.0, 1.5, 2.0, 3.0, 4.0]:
    E = 1 / (p + 1)
    n_thresh = 1 / E  # where n * E = 1, i.e., average sum = 1
    print(f"{p:>6.2f}  {E:>20.6f}  {n_thresh:>20.2f}  {'< ' + str(int(n_thresh)+1) + ' dims to fill budget':>30}")

print()
print("""
The average cost per coordinate is  1/(p+1).  The total budget is 1.
So the 'break-even' dimension where the average sum equals the budget is:

    n_break  =  p + 1.

For astroid (p = 2/3):  n_break = 5/3 = 1.67.  Budget OVERFLOWS by n = 2.
For ball (p = 2):       n_break = 3.    Budget overflows by n = 4.
For L^4 (p = 4):        n_break = 5.    Budget overflows by n = 6.

So smaller p means the budget fills faster.  By n = 100, the astroid's
average sum is  100 * 3/5 = 60,  sixty times the budget.  The ball's
average sum is  100 * 1/3 = 33,  thirty-three times.  Both overflow
massively, but the astroid is TWICE as far over budget.

The Gamma function in the denominator measures HOW IMPROBABLE it is
for the sum to stay under budget despite this overflow.  Tripling
the Gamma argument (n/2 to 3n/2) is the difference between 'unlikely'
and 'astronomically unlikely.'
""")


# ============================================================================
# 5.  The self-similar slicing: each 2D section is an L^p curve
# ============================================================================
print("=" * 90)
print("5.  SELF-SIMILAR SLICING: the 2D fiber at each p")
print("=" * 90)
print()
print("The knight's move slices off a 2D L^p 'circle'.  Its perimeter:")
print()

for p in [0.5, 2/3, 1.0, 2.0, 4.0]:
    # Perimeter of the L^p unit circle  |x|^p + |y|^p = 1.
    # Parametrize: x = cos^{2/p}(t) sgn(cos t), y = sin^{2/p}(t) sgn(sin t)
    # for t in [0, 2 pi].  Arc length via numerical integration.
    def arc_element(t, p=p):
        c = mp.cos(t)
        s = mp.sin(t)
        if abs(c) < 1e-15 or abs(s) < 1e-15:
            return mp.mpf(0)
        e = 2/p
        # dx/dt:
        dxdt = -e * mp.power(abs(c), e - 1) * mp.sin(t) * mp.sign(c)
        dydt =  e * mp.power(abs(s), e - 1) * mp.cos(t) * mp.sign(s)
        return mp.sqrt(dxdt**2 + dydt**2)

    perim = 4 * mp.quad(lambda t: arc_element(t, p), [0.001, mp.pi/2 - 0.001])
    name = {0.5: "super-astroid", 2/3: "astroid", 1.0: "diamond", 2.0: "circle", 4.0: "squircle"}
    print(f"  p = {p:.2f} ({name.get(p, ''):>14}):  perimeter = {mp.nstr(perim, 10)}")

print()
print(f"  p = 2.00 (circle):      2 pi     = {mp.nstr(2*mp.pi, 10)}")
print(f"  p = 0.67 (astroid):     6        = {mp.nstr(mp.mpf(6), 10)}")
print()
print("""
The circle has perimeter 2 pi = 6.283...
The astroid has perimeter 6.

These are CLOSE.  The astroid perimeter is 6/2pi = 95.5% of the circle's.
But the astroid AREA is 3 pi/8 = 1.178, while the circle area is pi = 3.14.
Astroid area is 37.5% of circle area.

So the astroid has nearly the same perimeter as the circle but much less
area.  It's "all boundary, no interior."  The perimeter-to-area ratio:

    Circle:   2 pi / pi       = 2.
    Astroid:  6 / (3 pi / 8)  = 16 / pi = 5.09.

The astroid is 2.5x more "boundary-heavy" than the circle.  This is the
geometric content of why corners dominate: the astroid wastes its
perimeter on cusps rather than enclosing volume.
""")
