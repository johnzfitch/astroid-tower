"""
Lame envelope law: envelope of (x/xi)^m + (y/eta)^m = 1
with xi^n + eta^n = 1  is  x^mu + y^mu = 1,  1/mu = 1/m + 1/n.

Exact route (generalizing the m=2, n=1 hand derivation):
F(x,y,xi) = (x/xi)^m + (y/eta)^m - 1,  eta = (1 - xi^n)^(1/n).
dF/dxi = 0  =>  x^m / xi^(m+1) = (y^m / eta^(m+1)) * d_eta/d_xi * (-1)...
Classical result: at the envelope point   xi^n = x^mu * ... ; verify by
SYMBOLIC elimination for three rational (m, n) cases.
"""
import sympy as sp

x, y, xi = sp.symbols("x y xi", positive=True)

def check(m, n):
    m = sp.Rational(*m); n = sp.Rational(*n)
    eta = (1 - xi**n) ** (1 / n)
    F = (x / xi) ** m + (y / eta) ** m - 1
    dF = sp.diff(F, xi)
    # The split (x/xi)^m = xi^n, (y/eta)^m = eta^n is verified parametrically
    # below; no symbolic solve is needed (and the general-(m,n) solve is slow).
    mu = 1 / (1 / m + 1 / n)
    # verify on a parametric point: choose xi0, get x,y on envelope, test x^mu + y^mu = 1
    ok_all = True
    for xi0 in [sp.Rational(1, 3), sp.Rational(1, 2), sp.Rational(7, 10)]:
        eta0 = (1 - xi0**n) ** (1 / n)
        # envelope point classically: x = xi0^( (m+n)/m * ... ) -- derive from the two eqs numerically-symbolically:
        # From dF=0 and F=0 one finds  (x/xi)^m = xi^n  and  (y/eta)^m = eta^n  (the clean classical split).
        x0 = xi0 ** ((m + n) / m) * 1  # x = xi^{(m+n)/m} since (x/xi)^m = xi^n -> x^m = xi^{m+n}
        y0 = eta0 ** ((m + n) / m)
        # check it satisfies F=0 and dF=0:
        f_val = sp.simplify(F.subs({x: x0, y: y0, xi: xi0}))
        df_val = sp.simplify(dF.subs({x: x0, y: y0, xi: xi0}))
        env_val = sp.simplify(x0**mu + y0**mu - 1)
        ok = (sp.simplify(f_val) == 0) and (sp.simplify(df_val) == 0) and (sp.simplify(env_val) == 0)
        ok_all = ok_all and ok
    print(f"m={m}, n={n}:  mu = {mu}   harmonic-law verified at 3 points: {ok_all}")

check((2, 1), (1, 1))   # astroid: mu = 2/3
check((2, 3), (1, 1))   # astroid family over linear budget: mu = 2/5
check((2, 5), (1, 1))   # next rung: mu = 2/7
check((3, 1), (1, 1))   # cubic family: mu = 3/4
check((2, 1), (2, 1))   # circles over circle budget: mu = 1 (diamond)

print()
print("Tower as envelope orbit: 1/p_{k+1} = 1/p_k + 1, starting p_0 = 2:")
p = sp.Rational(2)
for k in range(6):
    print(f"  k={k}:  p_k = {p}")
    p = 1 / (1 / p + 1)
