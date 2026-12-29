"""
Checks for Proposition 8.4 (the Euler curve is not panalgebraic).

The curve is p = a log(rho/c), with rho the distance of a point from the origin and p the
distance of its tangent from the origin.  Parameter: t = log(rho/c).

1. Symbolic: the two differential equations for E = exp(i omega) and z = exp(i mu), and the
   two coefficients of g'/g at t = infinity for a solution g = h t^m (1 + k/t + ...) of
   g' = n f g, f = (z^2-1)/(z^2+1), with rational functions h, k of z.
2. Numerical: integrate the curve from its radius of curvature R = rho^2/a alone, and check
   p = a log(rho/c), the equation for z, and the formulas that give rho, E, z, t back from
   x, y, y'.
3. Numerical: no polynomial of total degree <= 3 in x, y, y' vanishes on the arc.  The same
   test does find the equation of a curve that has one (y' = y).
"""
import sympy as sp
import mpmath as mp

print("1. symbolic")
t, a, c = sp.symbols("t a c", positive=True)
al = a / c
mu = sp.Function("mu")(t)
# sin(mu) = p/rho = al*t*exp(-t); differentiate and solve for mu'
mup = sp.solve(sp.diff(sp.sin(mu) - al * t * sp.exp(-t), t), sp.diff(mu, t))[0]
mup = mup.subs(sp.exp(-t), sp.sin(mu) / (al * t))
lam = 1 / t - 1
print("  mu' = (1/t-1) tan(mu):", sp.simplify(mup - lam * sp.tan(mu)) == 0)
z = sp.symbols("z")
tan_z = (z - 1 / z) / (sp.I * (z + 1 / z))          # tan(mu) in terms of z = e^{i mu}
f = sp.I * tan_z                                     # E'/E = i omega' = i tan(mu)
print("  E'/E = (z^2-1)/(z^2+1):", sp.simplify(f - (z**2 - 1) / (z**2 + 1)) == 0)
# g = h t^m (1 + k/t + k2/t^2 + ...); the prime is d/dt = partial_t + z' partial_z; u = 1/t
u, m, n = sp.symbols("u m n")
h, k, k2 = (sp.Function(v)(z) for v in ("h", "k", "k2"))
fz = (z**2 - 1) / (z**2 + 1)
tail = 1 + k * u + k2 * u**2
dt = lambda q: -u**2 * sp.diff(q, u) + (u - 1) * z * fz * sp.diff(q, z)
log_der = m * u + dt(h) / h + dt(tail) / tail
c0, c1 = [sp.series(log_der, u, 0, 2).removeO().coeff(u, j) for j in (0, 1)]
hz, kz = sp.diff(h, z), sp.diff(k, z)
print("  coefficient of 1   is -z f h_z/h:", sp.simplify(c0 + z * fz * hz / h) == 0)
print("  coefficient of 1/t is m + z f (h_z/h - k_z):",
      sp.simplify(c1 - (m + z * fz * (hz / h - kz))) == 0)
sol_h = sp.solve(sp.Eq(c0, n * fz), hz)[0]
sol_k = sp.solve(sp.Eq(c1.subs(hz, sol_h), 0), kz)[0]
print("  h_z/h =", sp.simplify(sol_h / h))
print("  k_z =", sp.apart(sp.simplify(sol_k), z))
print("  residues of k_z at z = 0, 1, -1:",
      [sp.factor(sp.residue(sp.simplify(sol_k), z, r)) for r in (0, 1, -1)])

print("2. numerical, a = 1.3, c = 0.7")
mp.mp.dps = 40
A, C = mp.mpf("1.3"), mp.mpf("0.7")
# start at t0 with polar angle 0 and with the tangent that the equation asks for
t0 = mp.mpf("0.3")
r0 = C * mp.e**t0
m0 = mp.asin(A * t0 / r0)
# arc length s, unknowns x, y, psi (angle of the tangent); psi' = 1/R = a/rho^2
F = lambda s, v: [mp.cos(v[2]), mp.sin(v[2]), A / (v[0]**2 + v[1]**2)]
sol = mp.odefun(F, 0, [r0, mp.mpf(0), m0], tol=mp.mpf(10)**-35)
worst = [mp.mpf(0)] * 6
for j in range(1, 13):
    x, y, psi = sol(mp.mpf(j) / 8)
    rho = mp.sqrt(x * x + y * y)
    p = x * mp.sin(psi) - y * mp.cos(psi)
    T = mp.log(rho / C)
    om = mp.atan2(y, x)
    m = psi - om
    Z, E = mp.expj(m), mp.expj(om)
    slope = mp.tan(psi)
    ds = rho / mp.cos(m)                              # ds/dt, since d rho/ds = cos(mu)
    mut = (A / rho**2 - mp.sin(m) / rho) * ds         # d mu/dt = (d psi/ds - d omega/ds) ds/dt
    d = [abs(p - A * T), abs(T - rho * (Z - 1 / Z) / (2j * A)),
         abs(mp.mpc(x, y) - rho * E), abs((E * Z)**2 - (1 + 1j * slope) / (1 - 1j * slope)),
         abs(1j * mut - (1 / T - 1) * (Z**2 - 1) / (Z**2 + 1)),
         abs(1j * p / rho**2 * ds - (Z**2 - 1) / (Z**2 + 1))]   # d omega/ds = p/rho^2
    worst = [max(u, v) for u, v in zip(worst, d)]
for name, v in zip(["p = a log(rho/c)", "t = rho sin(mu)/a", "x+iy = rho E", "(Ez)^2 from y'", "z'/z",
                    "E'/E"], worst):
    print("  %-18s largest error %s" % (name, mp.nstr(v, 3)))

print("3. smallest singular value of the matrix of monomials of degree <= 3 (columns scaled)")
def smallest(points, deg=3):
    ex = [(i, j, k) for i in range(deg + 1) for j in range(deg + 1 - i) for k in range(deg + 1 - i - j)]
    M = mp.matrix(len(points), len(ex))
    for r, (x, y, q) in enumerate(points):
        for col, (i, j, k) in enumerate(ex):
            M[r, col] = x**i * y**j * q**k
    for col in range(M.cols):
        nrm = mp.sqrt(sum(M[r, col]**2 for r in range(M.rows)))
        for r in range(M.rows):
            M[r, col] /= nrm
    return min(mp.svd_r(M, compute_uv=False))
pts = []
for j in range(60):
    x, y, psi = sol(mp.mpf(j) / 40)
    pts.append((x, y, mp.tan(psi)))
print("  Euler curve:", mp.nstr(smallest(pts), 3))
pts = [(mp.mpf(j) / 40, mp.exp(mp.mpf(j) / 40), mp.exp(mp.mpf(j) / 40)) for j in range(60)]
print("  y = e^x    :", mp.nstr(smallest(pts), 3), "(this one satisfies y' = y)")
