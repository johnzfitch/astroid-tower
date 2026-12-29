# Scripts for "The Astroid Tower"

Run any file with `python <name>.py` (numpy, sympy, mpmath). Stored output is in `output/`, produced on 2026-12-22 (the last two scripts of the table on 2026-12-25). Each takes under a minute.

| Script | Checks |
|---|---|
| `harmonic_envelope_law.py` | Theorems 2.1 and 3.1 |
| `envelope_ellipses.py` | Corollary 2.2; Proposition 4.1, step 2 |
| `cusp_invariant_derivation.py` | Proposition 4.1, step 1 |
| `amstein_map.py` | Proposition 4.1, step 3; Proposition 5.2; Lemma 6.1 |
| `grant_gift.py` | Proposition 3.2 |
| `zoomed_out.py`, `discovery_dump.py` | volume tables; the dimension p + 1 |
| `zack_bridge_check.py` | the series of Proposition 8.1 to order 4 |
| `level3_bridge_check.py` | the astroid is not literally X(3) |
| `mordell_real_axis.py` | the chamber sum of Proposition 8.1 |
| `hermite_mordell_hand_check.py`, `modular_defect_check.py` | the half-lattice decomposition and its defect |
| `chamber_kernel_checks.py` | Proposition 8.1, Lemma 8.3, Remarks 5.2, 6.2, 7.1 (written 2026-12-22) |
| `euler_curve.py` | Proposition 8.4: the identities in the proof, and a computed arc (written 2026-12-25, changed 2026-12-26) |
| `tangent_equation.py` | Section 10: the ladder, the evolute, the curve with three cusps (written 2026-12-25) |

All but the last three are the June 2026 session scripts, unchanged. Two of their printed remarks need care:

- `amstein_map.py`, item 7, tests a reflection that the deltoid does have (both distances are zero) and still prints "CONFIRMED". Ignore it. Proposition 7.1 rests on the symmetry-group argument.
- `mordell_real_axis.py` truncates the chamber sum at 80 terms and shows an error of 0.004. The terms decay like 1/n with alternating sign, so convergence is conditional, not absolute as the script says. `chamber_kernel_checks.py` accelerates the sum and agrees to better than 1e-8.
