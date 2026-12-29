"""
Checks for Section 10: the tangent equation y cos(tau) - x sin(tau) = f(tau) and the evolute.
"""
import sympy as sp

tau, phi, x, y, l, beta = sp.symbols("tau phi x y l beta", real=True)
line = lambda f, s: y * sp.cos(s) - x * sp.sin(s) - f

def envelope(f, s=tau):
    """Point where the line and its derivative in tau vanish."""
    sol = sp.solve([line(f, s), sp.diff(line(f, s), s)], [x, y], dict=True)[0]
    return sp.simplify(sol[x]), sp.simplify(sol[y])

# the ladder of length 1 from (0, sin phi) on the wall to (cos phi, 0) on the floor: tau = -phi
f = -sp.sin(2 * tau) / 2
on = line(f, tau).subs(tau, -phi)
print("ladder: both ends on the line y cos tau - x sin tau = -sin(2 tau)/2 at tau = -phi:",
      sp.simplify(on.subs({x: sp.cos(phi), y: 0})) == 0 and sp.simplify(on.subs({x: 0, y: sp.sin(phi)})) == 0)
X, Y = envelope(f)
print("envelope is the astroid (cos^3 phi, sin^3 phi) at tau = -phi:",
      sp.simplify((X - sp.cos(tau)**3).rewrite(sp.exp)) == 0 and sp.simplify((Y + sp.sin(tau)**3).rewrite(sp.exp)) == 0)

# evolute: function f'(tau - pi/2)
g = sp.diff(f, tau).subs(tau, tau - sp.pi / 2)
print("f'(tau - pi/2) = cos(2 tau) = 2 f(tau - pi/4):",
      sp.simplify(g - sp.cos(2 * tau)) == 0 and sp.simplify(g - 2 * f.subs(tau, tau - sp.pi / 4)) == 0)
# the envelope of the normals is the curve of the centers of curvature
xp, yp = sp.diff(X, tau), sp.diff(Y, tau)
k = (xp * sp.diff(yp, tau) - yp * sp.diff(xp, tau)) / (xp**2 + yp**2)
cx, cy = X - yp / k, Y + xp / k
ex, ey = envelope(g)
shift = {tau: tau + sp.pi / 2}
print("it is the curve of the centers of curvature:",
      all(abs(sp.N((d).subs(tau, v))) < 1e-12 for v in (0.3, 0.8, 2.1, 4.0)
          for d in (cx - ex.subs(shift), cy - ey.subs(shift))))
# turning a curve by beta replaces f(tau) by f(tau - beta)
Xr, Yr = envelope(f.subs(tau, tau - beta))
X0, Y0 = X.subs(tau, tau - beta), Y.subs(tau, tau - beta)
print("turn by beta:", all(abs(sp.N(d.subs({tau: v, beta: 0.4}))) < 1e-12 for v in (0.3, 1.9)
      for d in (Xr - (sp.cos(beta) * X0 - sp.sin(beta) * Y0), Yr - (sp.sin(beta) * X0 + sp.cos(beta) * Y0))))

# general harmonic f = -sin(k tau): factor k and angle pi/2 - pi/(2k)
kk = sp.symbols("k", positive=True)
F = -sp.sin(kk * tau)
G = sp.diff(F, tau).subs(tau, tau - sp.pi / 2)
print("f = -sin(k tau): f'(tau - pi/2) = k f(tau - pi/2 + pi/(2k)):",
      sp.simplify(sp.expand_trig(G - kk * F.subs(tau, tau - sp.pi / 2 + sp.pi / (2 * kk)))) == 0)
# three cusps: w(theta) = (2 e^{i theta} + e^{-2 i theta})/3
th = sp.symbols("theta", real=True)
wx, wy = (2 * sp.cos(th) + sp.cos(2 * th)) / 3, (2 * sp.sin(th) - sp.sin(2 * th)) / 3
# direction of the tangent: tau = -theta/2 (mod pi)
f3 = wy * sp.cos(-th / 2) - wx * sp.sin(-th / 2)
print("three cusps: f(tau) =", sp.simplify(sp.simplify(f3).subs(th, -2 * tau)),
      "| tangent direction ok:", sp.simplify(sp.diff(wy, th) * sp.cos(th / 2) + sp.diff(wx, th) * sp.sin(th / 2)) == 0)
