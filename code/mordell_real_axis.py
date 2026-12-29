"""
CORRECTED HERMITE-MORDELL VERIFICATION
======================================

Two classical objects to verify:

A. The dual-sum form (Poisson on half-line):
       Phi(u, t) = 1/2 + (1/2) Theta(u, t) + W(u, t)
   where W(u, t) is principal-value convergent.  Check convergence as K grows.

B. The Mordell integral on the REAL axis (where the Gaussian decays):
       h(u, t) := integral over R of  exp(-pi t x^2 - 2 pi u x)/cosh(pi x) dx
   This is the canonical absolutely-convergent classical object.
   Connection to chamber sums: h equals a sum of partial theta pieces.
"""

import mpmath as mp

mp.mp.dps = 30


def phi_direct(u, t, M=300):
    """sum_{m >= 0} exp(-pi t m^2 + 2 pi i u m)."""
    s = mp.mpc(0)
    for m in range(M + 1):
        term = mp.exp(-mp.pi * t * m * m + 2 * mp.pi * 1j * u * m)
        s += term
    return s


def theta_direct(u, t, M=200):
    s = mp.mpc(0)
    for m in range(-M, M + 1):
        s += mp.exp(-mp.pi * t * m * m + 2 * mp.pi * 1j * u * m)
    return s


def wall_W_pv(u, t, K):
    """W(u, t) = (1/(2 sqrt t)) sum_{k=-K}^{K} exp(-pi(u-k)^2/t) erf(i(u-k) sqrt(pi/t)).

       Symmetric truncation -> principal value as K -> infty.
       Convergence is like 1/K^2 with symmetric pairing.
    """
    s = mp.mpc(0)
    sqrt_t = mp.sqrt(t)
    sqrt_pi = mp.sqrt(mp.pi)
    for k in range(-K, K + 1):
        gauss = mp.exp(-mp.pi * (u - k) ** 2 / t)
        arg = 1j * (u - k) * sqrt_pi / sqrt_t
        s += gauss * mp.erf(arg)
    return s / (2 * sqrt_t)


# ----------------------------------------------------------------------------
# A. Verify the dual-sum form converges as K -> infty
# ----------------------------------------------------------------------------
print("=" * 78)
print("A.  Dual-sum form:  Phi = 1/2 + (1/2) Theta + W  (PV convergent in K)")
print("=" * 78)

u, t = mp.mpf("0.25"), mp.mpf("1")
pd = phi_direct(u, t)
half_theta = theta_direct(u, t) / 2
print(f"u = {float(u)}, t = {float(t)}")
print(f"Phi direct:                  {mp.nstr(pd, 18)}")
print(f"1/2 + (1/2)Theta:            {mp.nstr(mp.mpf('0.5') + half_theta, 18)}")
print(f"Target W = Phi - that:       {mp.nstr(pd - mp.mpf('0.5') - half_theta, 18)}")
print()
print("W computed at increasing symmetric truncations K:")
for K in [100, 500, 2000, 8000, 20000]:
    W_K = wall_W_pv(u, t, K)
    err = abs(pd - mp.mpf("0.5") - half_theta - W_K)
    print(f"   K = {K:>6}:  W = {mp.nstr(W_K, 18)},  |error| = {mp.nstr(err, 6)}")

# ----------------------------------------------------------------------------
# B. The Mordell integral on the real axis: absolutely convergent
# ----------------------------------------------------------------------------
print()
print("=" * 78)
print("B.  Mordell integral on the REAL axis  (absolutely convergent)")
print("=" * 78)


def mordell_real_axis(u, t, X=20):
    """h(u, t) = integral on R of exp(-pi t x^2 - 2 pi u x) / cosh(pi x) dx."""
    def integrand(x):
        return mp.exp(-mp.pi * t * x * x - 2 * mp.pi * u * x) / mp.cosh(mp.pi * x)
    return mp.quad(integrand, [-X, X])


# Compute h(u, t) and compare with a known classical evaluation.
# By residue calculus, h can be evaluated as a sum over poles  x = i(k+1/2).
# We compute h directly and tabulate values.

print("Direct numerical evaluation of Mordell h(u, t) at sample points:")
print(f"{'u':>8} {'t':>6}   {'h(u,t)':>40}")
for u_val, t_val in [(0.0, 1.0), (0.25, 1.0), (0.5, 1.0), (0.1, 0.5), (0.4, 2.0)]:
    h = mordell_real_axis(mp.mpf(u_val), mp.mpf(t_val))
    print(f"{u_val:>8.3f} {t_val:>6.2f}   {mp.nstr(h, 18):>40}")

print()
print("The Mordell integral h(u, t) is ALWAYS real for u, t real, because the")
print("integrand is real along R.  It equals a specific linear combination of")
print("partial theta functions (chamber sums), which we will now derive.")
print()

# ----------------------------------------------------------------------------
# Derive: h equals a sum of partial theta pieces
# ----------------------------------------------------------------------------
print("=" * 78)
print("C.  Connecting Mordell h to chamber sums")
print("=" * 78)
print(
    """
For x > 0:    1/cosh(pi x)  =  2 e^{-pi x} / (1 + e^{-2 pi x})
                            =  2 sum_{n >= 0} (-1)^n e^{-pi(2n+1) x}.

For x < 0:    1/cosh(pi x)  =  2 e^{pi x} / (1 + e^{2 pi x})
                            =  2 sum_{n >= 0} (-1)^n e^{+pi(2n+1) x}.

Substitute into h and integrate term-by-term:
h(u, t) = 2 sum_{n>=0} (-1)^n [  integral_0^inf  exp(-pi t x^2 - pi(2n+1+2u) x) dx
                              + integral_{-inf}^0  exp(-pi t x^2 + pi(2n+1-2u) x) dx ]

Each integral is a HALF-LINE Gaussian = error-function tail.  Call them
J_+(b) := int_0^inf exp(-pi t x^2 - pi b x) dx  and  J_-(b) similarly.

After completing the square in x:
  J_+(b)  =  (1 / (2 sqrt t)) exp(pi b^2 / (4 t)) erfc(b sqrt(pi/(4t)))

where erfc(z) = 1 - erf(z) is the complementary error function (decays for
large z, so the sum is absolutely convergent).

Thus:
h(u, t) = (1/sqrt t) sum_{n>=0} (-1)^n
          [  exp(pi(2n+1+2u)^2/(4t)) erfc((2n+1+2u) sqrt(pi/(4t))/sign)
           + exp(pi(2n+1-2u)^2/(4t)) erfc((2n+1-2u) sqrt(pi/(4t)))     ]

Both pieces are HALF-LINE sums weighted by erfc.  Each is a chamber sum.
"""
)


def j_plus(b, t):
    """J_+(b) = integral_0^inf exp(-pi t x^2 - pi b x) dx."""
    # Closed form via erfc
    arg = b * mp.sqrt(mp.pi / (4 * t))
    return mp.exp(mp.pi * b * b / (4 * t)) * mp.erfc(arg) / (2 * mp.sqrt(t))


def h_via_chamber_sums(u, t, N=80):
    s = mp.mpf(0)
    for n in range(N):
        sign = (-1) ** n
        s += sign * (j_plus(2 * n + 1 + 2 * u, t) + j_plus(2 * n + 1 - 2 * u, t))
    return 2 * s


print("Verification:  h via real-axis integral vs. h via erfc-weighted chamber sum")
print(f"{'u':>8} {'t':>6}  {'h_direct':>30}  {'h_via_chamber':>30}  {'|diff|':>10}")
for u_val, t_val in [(0.0, 1.0), (0.25, 1.0), (0.5, 1.0), (0.1, 0.5), (0.4, 2.0)]:
    hd = mordell_real_axis(mp.mpf(u_val), mp.mpf(t_val))
    hc = h_via_chamber_sums(mp.mpf(u_val), mp.mpf(t_val))
    err = abs(hd - hc)
    print(f"{u_val:>8.3f} {t_val:>6.2f}  {mp.nstr(hd, 16):>30}  {mp.nstr(hc, 16):>30}  {mp.nstr(err, 6):>10}")

print()
print("This identity is the classical Mordell-1933 result.  Both sides are")
print("ABSOLUTELY convergent: the integral converges because the Gaussian decays")
print("on R; the sum converges because erfc decays rapidly in its argument.")
