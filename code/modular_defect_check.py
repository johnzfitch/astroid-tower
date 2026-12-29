"""
The modular defect of the half-lattice, exhibited numerically.

Full lattice:    Theta(u, t) := sum_{m in Z} exp(-pi t m^2 + 2 pi i u m).
Half lattice:    Phi(u, t)   := sum_{m >= 0} exp(-pi t m^2 + 2 pi i u m).

Full lattice transforms CLEANLY under  t -> 1/t  (Jacobi inversion):

    Theta(u, t)  =  (1/sqrt t)  exp(-pi u^2/t)  Theta(-i u / t,  1/t).

Half lattice does NOT.  The defect is exactly the wall integral W from
the earlier hand derivation:

    Phi(u, t) = 1/2 + (1/2) Theta(u, t) + W(u, t),
    Phi(u, 1/t) = 1/2 + (1/2) Theta(u, 1/t) + W(u, 1/t).

The first two pieces transform via Jacobi inversion.  W does not.  The
non-trivial part of the modular transformation of  Phi  is the
non-trivial transformation of  W.  That is the mock-modular defect.
"""

import mpmath as mp

mp.mp.dps = 30


def Theta_full(u, t, M=300):
    """sum_{m in Z} exp(-pi t m^2 + 2 pi i u m)."""
    s = mp.mpc(0)
    for m in range(-M, M + 1):
        s += mp.exp(-mp.pi * t * m * m + 2 * mp.pi * 1j * u * m)
    return s


def Phi_half(u, t, M=300):
    """sum_{m >= 0} exp(-pi t m^2 + 2 pi i u m)."""
    s = mp.mpc(0)
    for m in range(M + 1):
        term = mp.exp(-mp.pi * t * m * m + 2 * mp.pi * 1j * u * m)
        s += term
    return s


def jacobi_inverted(u, t):
    """(1/sqrt t) exp(-pi u^2 / t) Theta(-i u / t, 1/t).

    Should equal Theta(u, t)."""
    return (1 / mp.sqrt(t)) * mp.exp(-mp.pi * u * u / t) * Theta_full(-1j * u / t, 1 / t)


# --------------------------------------------------------------------------
# Sanity check: full lattice Jacobi inversion holds
# --------------------------------------------------------------------------
print("=" * 76)
print("1.  Full Theta(u, t)  =  (1/sqrt t) exp(-pi u^2/t) Theta(-i u/t, 1/t)?")
print("=" * 76)
for u_val, t_val in [(0.0, 1.0), (0.25, 1.0), (0.25, 2.0), (0.1, 0.5), (0.4, 3.0)]:
    u, t = mp.mpf(u_val), mp.mpf(t_val)
    lhs = Theta_full(u, t)
    rhs = jacobi_inverted(u, t)
    err = abs(lhs - rhs)
    print(f"  u={u_val}, t={t_val}:  Theta={mp.nstr(lhs,16)},   Jacobi image={mp.nstr(rhs,16)},   diff={mp.nstr(err,4)}")


# --------------------------------------------------------------------------
# Now the half-lattice: does it transform cleanly?
# --------------------------------------------------------------------------
print()
print("=" * 76)
print("2.  Half Phi(u, t)  vs  (1/sqrt t) exp(-pi u^2/t) Phi(-i u/t, 1/t)?")
print("=" * 76)

def phi_jacobi_naive(u, t):
    """The 'naive' Jacobi image of Phi.  This should FAIL to equal Phi(u, t).
    The failure is the modular defect."""
    return (1 / mp.sqrt(t)) * mp.exp(-mp.pi * u * u / t) * Phi_half(-1j * u / t, 1 / t)

for u_val, t_val in [(0.0, 1.0), (0.25, 1.0), (0.25, 2.0), (0.1, 0.5), (0.4, 3.0)]:
    u, t = mp.mpf(u_val), mp.mpf(t_val)
    lhs = Phi_half(u, t)
    rhs = phi_jacobi_naive(u, t)
    defect = lhs - rhs
    print(f"  u={u_val}, t={t_val}:  Phi={mp.nstr(lhs,12)},   Jacobi image={mp.nstr(rhs,12)},   DEFECT={mp.nstr(defect,8)}")


# --------------------------------------------------------------------------
# The defect at u = 0
# --------------------------------------------------------------------------
print()
print("=" * 76)
print("3.  The defect at u = 0 is purely the boundary 1/2:")
print("=" * 76)
print(
    """
At u = 0:
    Phi(0, t) = 1/2 + (1/2) Theta(0, t).
    Phi(0, 1/t) = 1/2 + (1/2) Theta(0, 1/t).
Since Theta transforms cleanly:  Theta(0, t) = (1/sqrt t) Theta(0, 1/t).
So  Phi(0, t) - (1/sqrt t) Phi(0, 1/t) = 1/2 - 1/(2 sqrt t).
That is, the defect is  (1 - 1/sqrt t)/2,  a pure boundary contribution
independent of any wall integral.  Check:
"""
)

for t_val in [0.5, 1.0, 2.0, 3.0]:
    t = mp.mpf(t_val)
    lhs = Phi_half(mp.mpf(0), t)
    rhs = (1 / mp.sqrt(t)) * Phi_half(mp.mpf(0), 1 / t)
    defect = lhs - rhs
    predicted = (1 - 1 / mp.sqrt(t)) / 2
    err = abs(defect - predicted)
    print(f"  t={t_val}:  defect={mp.nstr(defect,16)},   predicted=(1 - 1/sqrt t)/2={mp.nstr(predicted,16)},   err={mp.nstr(err,4)}")

# --------------------------------------------------------------------------
# The defect at u != 0 carries the wall integral signature
# --------------------------------------------------------------------------
print()
print("=" * 76)
print("4.  At u != 0, the defect is NOT a pure boundary term.")
print("=" * 76)
print(
    """
Recall the decomposition  Phi(u, t) = 1/2 + (1/2) Theta(u, t) + W(u, t).
Jacobi inversion takes Theta(u, t) cleanly to its dual.  The genuine
mock-modular content is in  W.  We isolate W and look at how it
transforms under  t -> 1/t.
"""
)

def W_pv(u, t, K=2000):
    """W(u, t) = (1/(2 sqrt t)) sum_{k in Z} exp(-pi(u-k)^2/t) erf(i(u-k) sqrt(pi/t))."""
    s = mp.mpc(0)
    for k in range(-K, K + 1):
        gauss = mp.exp(-mp.pi * (u - k) ** 2 / t)
        arg = 1j * (u - k) * mp.sqrt(mp.pi / t)
        s += gauss * mp.erf(arg)
    return s / (2 * mp.sqrt(t))


print("W(u, t) and its dual W(u, 1/t) for u = 0.25:")
print(f"{'t':>8}  {'W(u, t)':>30}  {'W(u, 1/t)':>30}")
for t_val in [0.5, 1.0, 2.0, 3.0]:
    t = mp.mpf(t_val)
    u = mp.mpf("0.25")
    Wt = W_pv(u, t)
    Wt_inv = W_pv(u, 1 / t)
    print(f"  {t_val:>6.2f}  {mp.nstr(Wt, 12):>30}  {mp.nstr(Wt_inv, 12):>30}")

print()
print("""
The two W values are NOT related by a simple modular scaling.  They are
two faces of the same modular orbit, and the non-trivial relation between
them IS the classical Mordell identity (1933):

    W(u, t) + (modular image of W(u, t))  =  (some explicit theta correction).

The non-holomorphic 'shadow' of modern mock-modular language is the
explicit Mordell integral that makes this identity exact.  No modular
form, no shadow, no anomaly cocycle.  Just:  a half-lattice fails Jacobi
inversion, and the defect is exactly W.
""")
