"""
LEVEL-3 / HESSE / ASTROID VERIFICATION
=====================================

Probe the classical bridge:
  - Hauptmodul on Gamma(3) and its four cusps
  - Cuspidal-cubic local form at the four X(3) cusps
  - Real-locus image of the level-3 modular function and astroid

We avoid claiming an identification; we just dump the data and compare.
"""

import sympy as sp
import mpmath as mp

mp.mp.dps = 40

# ----------------------------------------------------------------------------
# 1. Eta-quotient Hauptmodul on Gamma(3)
# ----------------------------------------------------------------------------
def eta(tau, terms=200):
    """Dedekind eta via q-expansion eta = q^{1/24} prod (1 - q^n)."""
    q = mp.exp(2j * mp.pi * tau)
    prod = mp.mpc(1)
    qn = mp.mpc(1)
    for n in range(1, terms):
        qn *= q
        prod *= (1 - qn)
    return mp.exp(2j * mp.pi * tau / 24) * prod


def t3(tau, terms=200):
    """Hauptmodul for Gamma(3):  t = (eta(tau) / eta(3 tau))^{12}.
    Classical fact (Klein-Fricke): t generates the function field of X(3)."""
    return (eta(tau, terms) / eta(3 * tau, terms)) ** 12


def t3_alt(tau, terms=200):
    """Alternative normalization:  s = (eta(3 tau) / eta(tau))^{12}."""
    return (eta(3 * tau, terms) / eta(tau, terms)) ** 12


def j_invariant(tau, terms=200):
    """Numerical j via the relation 
         j = ((eta(tau)^{24} + 27 eta(3 tau)^{24})^3) / (eta(tau)^{24} eta(3 tau)^{24}) * 256 /16 ?
    Use the direct definition through E_4, E_6 instead for simplicity."""
    q = mp.exp(2j * mp.pi * tau)
    # Eisenstein series E_4 = 1 + 240 sum n^3 q^n / (1 - q^n)
    E4 = mp.mpc(1)
    E6 = mp.mpc(1)
    for n in range(1, terms):
        qn = q ** n
        E4 += 240 * n ** 3 * qn / (1 - qn)
        E6 -= 504 * n ** 5 * qn / (1 - qn)
    return 1728 * E4 ** 3 / (E4 ** 3 - E6 ** 2)


print("=" * 70)
print("Level-3 Hauptmodul at sample tau (high in upper half-plane)")
print("=" * 70)

# Sample 5 points in the upper half-plane
sample_taus = [
    mp.mpc(0, 0.5),
    mp.mpc(0, 1.0),
    mp.mpc(0, 2.0),
    mp.mpc(0.5, 0.5),
    mp.mpc(0.5, 1.0),
]
print(f"{'tau':>22}   {'t3 (eta/eta(3))^12':>30}   {'j(tau)':>30}")
for tau in sample_taus:
    t = t3(tau)
    jv = j_invariant(tau)
    print(f"{str(tau):>22}   {str(mp.nstr(t, 8)):>30}   {str(mp.nstr(jv, 8)):>30}")

# ----------------------------------------------------------------------------
# 2. Modular equation:  j and t3 are related by a polynomial of degree 12
# ----------------------------------------------------------------------------
# Klein-Fricke:  j = (t + 27)(t + 3)^3 / t.
# Test this numerically.
print()
print("=" * 70)
print("Klein-Fricke relation:  j(tau) = (t + 27)(t + 3)^3 / t  ?")
print("=" * 70)
for tau in sample_taus:
    t = t3(tau)
    jv = j_invariant(tau)
    rhs = (t + 27) * (t + 3) ** 3 / t
    diff = abs(jv - rhs) / max(abs(jv), 1e-20)
    print(
        f"  tau = {str(tau):>20}   j={mp.nstr(jv,6)}   "
        f"(t+27)(t+3)^3/t = {mp.nstr(rhs,6)}   |rel diff|={mp.nstr(diff,6)}"
    )

# ----------------------------------------------------------------------------
# 3. Cusps of Gamma(3) and their image under t3
# ----------------------------------------------------------------------------
print()
print("=" * 70)
print("Behaviour of t3 at the cusps")
print("=" * 70)

# As tau -> i*infty, eta(tau) ~ q^{1/24}, eta(3 tau) ~ q^{1/8}.
# So eta(tau)/eta(3 tau) ~ q^{1/24 - 1/8} = q^{-1/12}.
# So t3 = (eta/eta(3))^{12} ~ q^{-1}.
# Verify numerically.
print("\nAs tau -> i*infty (q -> 0):")
for Im_tau in [1, 2, 4, 8]:
    tau = mp.mpc(0, Im_tau)
    q = mp.exp(2j * mp.pi * tau)
    t = t3(tau)
    print(f"  Im(tau) = {Im_tau}:   |q| = {mp.nstr(abs(q),6)},   |t3| = {mp.nstr(abs(t),6)},   t3 * q ~ {mp.nstr(t*q,6)}")

# As tau -> 0, use modular transformation: eta(-1/tau) = sqrt(-i*tau) * eta(tau).
# So we approach via tau -> 0+ along the imaginary axis from above.
print("\nAs tau -> 0+ (using modular transformation):")
for Im_tau_inv in [1, 2, 4, 8]:
    tau = mp.mpc(0, 1.0 / Im_tau_inv)
    t = t3(tau)
    print(f"  Im(tau) = 1/{Im_tau_inv}:   |t3| = {mp.nstr(abs(t),6)}")


# ----------------------------------------------------------------------------
# 4. The Hesse-pencil parameter
# ----------------------------------------------------------------------------
# The Hesse pencil X^3 + Y^3 + Z^3 - 3 mu XYZ = 0 has j(mu) = mu^3 (mu^3 + 8)^3 / (mu^3 - 1)^3.
# Compare with j = (t+27)(t+3)^3 / t.
# Set mu^3 = m.  Then j = m (m+8)^3 / (m-1)^3.
# If t = -27 m^3 / (m-1)^3 or similar, we have a coincidence.
print()
print("=" * 70)
print("Hesse pencil j-invariant vs. level-3 Hauptmodul")
print("=" * 70)

mu = sp.Symbol("mu")
m = sp.Symbol("m")
t = sp.Symbol("t")

# j-invariant of the Hesse cubic X^3+Y^3+Z^3-3*mu*X*Y*Z:
j_hesse = mu**3 * (mu**3 + 8)**3 / (mu**3 - 1)**3
print("Hesse-pencil j-invariant:")
print(f"  j(mu) = mu^3 (mu^3 + 8)^3 / (mu^3 - 1)^3")
print(f"  Cusps where j = infty:  mu^3 = 1, i.e.  mu in {{1, zeta_3, zeta_3^2}}")
print(f"  And the limit cusp at mu = infty.")
print("  Total: 4 cusps,  matching cusp count of  Gamma(3)\\H.")

# Symbolic check:  if  t = -27/(mu-1)^3 * mu * ?  let's try to invert the Klein-Fricke
# relation.  j = (t+27)(t+3)^3 / t  should equal mu^3 (mu^3+8)^3/(mu^3-1)^3 when t is
# expressed in terms of mu.  Try the ansatz  t = mu^3 * f(mu).
# This is messy; just verify the cusp count agrees.

# Klein-Fricke j formula has cusps at t = 0 and t = -3 and t = -27 and t = infty.
# Set j = (t+27)(t+3)^3 / t.  We need to find values of t where j -> infty.  These are
# t = 0 and t = infty.  But we also need values where t is finite.  Hmm.  Let me
# enumerate the 4 cusps of Gamma(3) via the cusp orbits.
print("\nFour cusps of Gamma(3):")
print("  i*infty:     t3 = oo")
print("  0:            t3 = ?  (compute via modular transform)")
print("  1/3:          t3 = ?")
print("  2/3:          t3 = ?")

# Numerically estimate t at the other cusps using modular transformations.
# For tau -> 0, use eta(-1/tau) = sqrt(-i tau) eta(tau).
# t3(tau) = (eta(tau) / eta(3 tau))^{12}, so
# t3(-1/tau) = (eta(-1/tau) / eta(-3/tau))^{12}.
# Using eta(-3/tau) = ... actually we should use tau -> 0 approach via Im(tau) shrinking.
for Im_tau_small in [0.1, 0.05, 0.02]:
    tau = mp.mpc(0, Im_tau_small)
    print(f"  tau = i*{Im_tau_small}:  t3 = {mp.nstr(t3(tau),6)}")
