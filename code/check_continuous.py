"""Finite changes in productivity in the example with a continuum of types (Proposition 3(b)). Floating point.

Takes the welfare weights and G/Y implied by the baseline of certify_continuous.py as given and solves the
first-order conditions as a boundary value problem for each productivity level.
Usage: python3 check_continuous.py [e ...]   (default .5 .3).  With --save FILE the schedules for e = .3 are
written for Figure 1. Exit code 0 only if the baseline is reproduced and earnings stay increasing."""
import sys
import numpy as np
from scipy.integrate import cumulative_simpson, simpson, solve_bvp, solve_ivp
from scipy.interpolate import CubicSpline
S = 3.5; D = 8.
lx = lambda L: 2 * L - np.log(np.exp(L) + D); ga = lambda L: 1 + D / (np.exp(L) + D); u = lambda L: L - D * np.exp(-L)
tax = lambda s: (.4 * np.sin(np.pi * s / S), .4 * np.pi / S * np.cos(np.pi * s / S))
def run(e, save=None):
    K = 1 + 1 / e; sg = np.linspace(0, S, 2001)
    def rhs(s, L): t, dt = tax(s); z = np.exp(s) * (np.exp(s) * (1 - t) / np.exp(lx(L)))**e; return z * ((1 + e) * (1 - t) - e * dt) / (np.exp(L) + e * z * (1 - t) * ga(L))
    L0 = solve_ivp(lambda s, y: [rhs(s, y[0])], (0, S), [np.log(2.)], rtol=1e-12, atol=1e-13, t_eval=sg, method='DOP853').y[0]
    t, dt = tax(sg); x = np.exp(lx(L0)); n = np.exp(sg); l = (n * (1 - t) / x)**e; c = np.exp(L0); z = n * l
    w = CubicSpline(sg, x + x / K * (dt / (1 - t)**2 + t / (1 - t) * ga(L0) * rhs(sg, L0))); k = 1 - simpson(c, x=sg) / simpson(z, x=sg)
    def alloc(s, U, M, a):                                    # ln c from utility and costate
        L = np.interp(s, sg, L0); n = a * np.exp(s)
        for _ in range(60):
            X = np.exp(lx(L)); h = n / (X + K * M); y = h**(1 + e); d = np.clip((u(L) - y / K - U) / (np.exp(L) / X + (1 + e) / K * y * X * ga(L) / (X + K * M)), -.3, .3); L = L - d
            if abs(d).max() < 1e-14: break
        return L, np.exp(lx(L)), h**e, n
    def solve(a, g=None):
        def f(s, Y, q): L, X, l, n = alloc(s, Y[0], Y[1], a); return np.array([l**K, q[0] * w(s) - X, (1 - k) * n * l - np.exp(L)])
        y0 = np.array([u(L0) - l**K / K, x * t / ((1 - t) * K), cumulative_simpson((1 - k) * z - c, x=sg, initial=0)])[:, ::10]
        r = solve_bvp(f, lambda A, B, q: np.array([A[1], B[1], A[2], B[2]]), sg[::10] if g is None else g.x, y0 if g is None else g.y, p=[1.] if g is None else g.p, tol=1e-9, max_nodes=20000)
        if r.status: raise SystemExit('FAILED: boundary value problem')
        L, X, h, m = alloc(sg, *r.sol(sg)[:2], a); return r, 1 - X * h**(1 / e) / m, m * h
    b, t1, _ = solve(1.); ok = abs(t1 - t).max() < 1e-7; out = [sg, 100 * t1]
    print(f'e = {e:g}, G/Y = {k:.5f}; baseline schedule reproduced: {bool(ok)}')
    for a in (1.01, 1.1, 1.3):
        b, t2, z2 = solve(a, b); d = 100 * (t2 - t1); at = lambda v: 100 * np.interp(np.log(1.4), sg, v); inc = bool((np.diff(z2) > 0).all()); ok &= inc; out.append(d)
        print(f'  productivity x {a}: largest rise {d.max():.3f} points, at n = 1.4 from {at(t1):.2f}% to {at(t2):.2f}%, largest fall {-d.min():.3f} points; rates rise for {100 * (d > 1e-6).mean():.0f}% of types; earnings increasing: {inc}')
    if save: np.savetxt(save, np.round(np.column_stack(out), 4) + 0., fmt='%.4f')
    return ok
if __name__ == '__main__':
    a = sys.argv[1:]; save = None
    if '--save' in a: i = a.index('--save'); save = a[i + 1]; del a[i:i + 2]
    if not all([run(float(v), save if float(v) == .3 else None) for v in a or ['.5', '.3']]): raise SystemExit('FAILED')
