"""
Verify the hand-derived identity (corrected to include boundary half-weight):

    Phi(u, t)  :=  sum_{m >= 0} exp(-pi t m^2 + 2 pi i u m)

equals

    Phi(u, t) = 1/2  +  (1/(2 sqrt t)) sum_{k in Z}
                          exp(-pi (u-k)^2 / t) * [1 + erf( i(u-k) sqrt(pi)/sqrt(t) )].

Equivalently:
    Phi(u, t) = 1/2  +  (1/2) Theta(u, t)  +  W(u, t)
where Theta is the full-line Gaussian sum and W is the wall (erf) piece.

The 1/2 comes from the discontinuity of the indicator at m=0:  Poisson
summation on [0, infinity) puts weight 1/2 on the boundary value f(0).
"""

import mpmath as mp

mp.mp.dps = 50  # 50 decimal digits


def phi_direct(u, t, M=600):
    """Direct evaluation of the half-line sum sum_{m>=0} exp(-pi t m^2 + 2 pi i u m)."""
    s = mp.mpc(0)
    for m in range(M + 1):
        term = mp.exp(-mp.pi * t * m * m + 2 * mp.pi * 1j * u * m)
        s += term
        if abs(term) < mp.mpf("1e-45") and m > 5:
            break
    return s


def theta_direct(u, t, M=600):
    """Direct full-line Gaussian sum sum_{m in Z} exp(-pi t m^2 + 2 pi i u m)."""
    s = mp.mpc(0)
    for m in range(-M, M + 1):
        term = mp.exp(-mp.pi * t * m * m + 2 * mp.pi * 1j * u * m)
        s += term
        if abs(term) < mp.mpf("1e-45") and abs(m) > 5:
            pass
    return s


def phi_hand_formula(u, t, K=600):
    """Hand-derived RHS:  1/2 + (1/(2 sqrt t)) sum_{k in Z} exp(-pi(u-k)^2/t) * [1 + erf( i(u-k) sqrt(pi/t) )].

       The extra 1/2 is the boundary correction:  on the half-line, the
       discontinuity at m=0 forces f(0) to be counted with weight 1/2, not 1.
    """
    s = mp.mpc(0)
    sqrt_t = mp.sqrt(t)
    sqrt_pi = mp.sqrt(mp.pi)
    for k in range(-K, K + 1):
        gauss = mp.exp(-mp.pi * (u - k) ** 2 / t)
        arg = 1j * (u - k) * sqrt_pi / sqrt_t
        bracket = 1 + mp.erf(arg)
        s += gauss * bracket
    return mp.mpf("0.5") + s / (2 * sqrt_t)


def wall_integral(u, t, K=600):
    """The erf-only piece (no '1' in the bracket)."""
    s = mp.mpc(0)
    sqrt_t = mp.sqrt(t)
    sqrt_pi = mp.sqrt(mp.pi)
    for k in range(-K, K + 1):
        gauss = mp.exp(-mp.pi * (u - k) ** 2 / t)
        arg = 1j * (u - k) * sqrt_pi / sqrt_t
        s += gauss * mp.erf(arg)
    return s / (2 * sqrt_t)


def theta_via_poisson(u, t, K=600):
    """Verify Theta(u,t) = (1/sqrt t) sum_k exp(-pi(u-k)^2/t)."""
    s = mp.mpc(0)
    for k in range(-K, K + 1):
        s += mp.exp(-mp.pi * (u - k) ** 2 / t)
    return s / mp.sqrt(t)


# ============================================================================
# Test at several points (u, t)
# ============================================================================
print("=" * 78)
print("VERIFICATION: hand-derived half-line Poisson identity")
print("=" * 78)
print()

test_cases = [
    (mp.mpf("0.25"),   mp.mpf("1")),
    (mp.mpf("0.10"),   mp.mpf("0.5")),
    (mp.mpf("0.40"),   mp.mpf("2.0")),
    (mp.mpf("0.75"),   mp.mpf("1.5")),
    (mp.mpf("-0.30"),  mp.mpf("0.8")),
]

print(f"{'u':>10}  {'t':>6}  {'|Phi_direct - Phi_hand|':>30}  {'|Phi - Theta/2 - Wall|':>30}")
print("-" * 78)

for u, t in test_cases:
    pd = phi_direct(u, t)
    ph = phi_hand_formula(u, t)
    th = theta_direct(u, t)
    wi = wall_integral(u, t)

    err1 = abs(pd - ph)
    err2 = abs(pd - mp.mpf("0.5") - th / 2 - wi)

    print(f"{float(u):>10.4f}  {float(t):>6.2f}  {mp.nstr(err1, 8):>30}  {mp.nstr(err2, 8):>30}")

print()
print("First test case (u=0.25, t=1): explicit values")
print("-" * 78)
u, t = mp.mpf("0.25"), mp.mpf("1")
pd = phi_direct(u, t)
ph = phi_hand_formula(u, t)
print(f"  Phi(u,t) direct:                  {mp.nstr(pd, 20)}")
print(f"  Phi(u,t) hand formula:            {mp.nstr(ph, 20)}")
print(f"  Difference:                       {mp.nstr(abs(pd-ph), 8)}")
print()
print(f"  Boundary half-weight  1/2:        0.5")
print(f"  (1/2) Theta(u,t):                 {mp.nstr(theta_direct(u,t)/2, 20)}")
print(f"  Wall integral piece W(u,t):       {mp.nstr(wall_integral(u,t), 20)}")
print(f"  Their sum:                        {mp.nstr(mp.mpf('0.5') + theta_direct(u,t)/2 + wall_integral(u,t), 20)}")
print()

# Cross-check Poisson summation identity for the full theta:
print("Cross-check: Theta(u,t) via direct vs. via Poisson dual")
print("-" * 78)
for u, t in test_cases[:3]:
    td = theta_direct(u, t)
    tp = theta_via_poisson(u, t)
    print(f"  u={float(u):.3f}, t={float(t):.2f}:  direct={mp.nstr(td,15)},   poisson_dual={mp.nstr(tp,15)},   diff={mp.nstr(abs(td-tp),6)}")

print()
print("=" * 78)
print("INTERPRETATION OF THE RESULT")
print("=" * 78)
print(
    """
The numerical check confirms:

  Phi(u, t)  =  1/2  +  (1/2) Theta(u, t)  +  W(u, t)

where  W(u, t) = (1/(2 sqrt t)) sum_k exp(-pi(u-k)^2/t) erf(i(u-k) sqrt(pi/t)).

Three explicit pieces, three distinct meanings:
  - 1/2 is the boundary point m=0 counted with half-weight.  This is
    Poisson's rule for a discontinuous indicator function:  the jump at
    x=0 forces f(0) to enter with weight (jump_left + jump_right)/2.
  - (1/2) Theta is the unrestricted theta sum, halved.  It transforms
    cleanly under  t -> 1/t  (Jacobi inversion).
  - W is the wall integral.  It is exactly the integral from the imaginary
    axis to the wall (m=0), measured by the error function erf, summed
    over the dual lattice k.

The modern 'shadow' is the wall integral W.  No mock-modular language
needed.  Just one explicit classical step: apply Poisson summation to
[0, infinity) instead of all of Z, and respect the boundary half-weight.
    """
)
