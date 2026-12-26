"""Welfare cost of keeping marginal rates fixed when fiscal needs rise (Section 6). Floating point, no proof.

Economy of Section 6 with logarithmic utility and e = .5, but with a continuum of types: ln n = N(0, .25) + Exp(2), cut at
the 1st and the 99.99th percentile. The optimum solves U' = y, M' = (q-x)f in s = ln n with M = 0 at both ends
(collocation). If the government cuts the transfer by d and keeps marginal rates as a function of income, a type s now
chooses the earnings that type m chose before, where
  s = m + ln(1 - d/c(m))/kappa,
because (1-t) at those earnings is c(m) z^(kappa-1)/m^kappa. Above the highest initial earnings the marginal rate is zero.
Nothing is interpolated and at d = 0 the initial optimum is reproduced. The loss is measured by the extra revenue that
would lower welfare by as much if the schedule were fully adjusted.
The requirement that earnings do not decrease with the wage is not imposed. At the optima computed here it is violated
slightly by the lowest .3% of types, who would be bunched. audit/pooled_welfare.py, a separate program by GPT-6.2 that
solves for this bunch, gives the same losses to the digits reported in the paper.
Usage: python3 welfare_cost.py"""
import sys
import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
from scipy.stats import norm
SD, AL, E, K = .5, 2., .5, 3.
tail = lambda x: np.exp(-AL * x + (AL * SD)**2 / 2 + norm.logcdf(x / SD - AL * SD)); cdf = lambda x: norm.cdf(x / SD) - tail(x)
A0, B0 = (brentq(lambda x: cdf(x) - v, -8, 14, xtol=1e-15) for v in (.01, 1 - 1e-4)); MASS = cdf(B0) - cdf(A0)
f = lambda s: AL * tail(s) / MASS
F = lambda s: (cdf(s) - cdf(A0)) / MASS
def alloc(s, U, M):                                           # y, x = c, z from utility and M = integral of (x-q)f above s
    mu, ly = K * M / f(s), np.zeros_like(s) - .5
    for _ in range(200):
        x = np.exp(U + np.exp(ly) / K); g = np.maximum(x + mu, 1e-300); st = (np.log(g) - s - (1 / K - 1) * ly) / (x * np.exp(ly) / K / g - (1 / K - 1)); ly = ly - np.clip(st, -1, 1)
        if np.abs(st).max() < 1e-14: break
    y = np.exp(ly); return y, np.exp(U + y / K), np.exp(s) * y**(1 / K)
GX, GW = np.polynomial.legendre.leggauss(12)
def nodes(a, b, panels):
    g = np.linspace(a, b, panels + 1); h = np.diff(g) / 2; m = (g[1:] + g[:-1]) / 2; return (m[:, None] + h[:, None] * GX).ravel(), (h[:, None] * GW).ravel()
class Economy:
    def __init__(self, tol, panels): self.tol, self.panels = tol, panels; self.s, w = nodes(A0, B0, panels); self.w = w * f(self.s)
    def solve(self, q, guess=None):
        def rhs(s, Y): y, x, _ = alloc(s, *Y); return np.vstack([y, (q - x) * f(s)])
        if guess is None: g = np.linspace(A0, B0, 400); v = np.vstack([np.log(q) - .3 + .25 * (g - A0), 1e-3 * np.sin(np.pi * (g - A0) / (B0 - A0))])
        else: g, v = guess.x, guess.y
        r = solve_bvp(rhs, lambda a, b: np.array([a[1], b[1]]), g, v, tol=self.tol, max_nodes=200000)
        if r.status: raise SystemExit('FAILED: ' + r.message)
        return r
    def totals(self, r): U = r.sol(self.s); _, x, z = alloc(self.s, *U); return dict(r=r, G=(self.w * (z - x)).sum(), Y=(self.w * z).sum(), W=(self.w * U[0]).sum())
    def at(self, target, lo, hi, guess):
        q = brentq(lambda v: target(self.totals(self.solve(np.exp(v), guess))), lo, hi, xtol=1e-13, rtol=1e-14); return dict(self.totals(self.solve(np.exp(q), guess)), q=np.exp(q))
    def unadjusted(self, A, d):                               # welfare and surplus after a cut d in the transfer
        r = A['r']; b = np.array([B0]); _, xb, zb = (v[0] for v in alloc(b, *r.sol(b))); new = lambda m: m + np.log(1 - d / alloc(m, *r.sol(m))[1]) / K
        s1 = new(b)[0]; s, w = nodes(A0, s1, self.panels); lo, hi = np.full_like(s, A0), np.full_like(s, B0)
        for _ in range(60): m = (lo + hi) / 2; c = new(m) < s; lo, hi = np.where(c, m, lo), np.where(c, hi, m)
        _, x, z = alloc(m, *r.sol(m)); p, n, first = w * f(s), np.exp(s), m[0]; c = x - d; W = (p * (np.log(c) - (z / n)**K / K)).sum(); G = (p * (z - c)).sum()
        s, w = nodes(s1, B0, 8); p, n = w * f(s), np.exp(s); lo, hi = np.full_like(s, zb), np.full_like(s, 3 * zb)
        for _ in range(60): z = (lo + hi) / 2; c = 1 / (xb - d + z - zb) > z**(K - 1) / n**K; lo, hi = np.where(c, z, lo), np.where(c, hi, z)
        c = xb - d + z - zb; return W + (p * (np.log(c) - (z / n)**K / K)).sum(), G + (p * (z - c)).sum(), first
def direct(A, d):                                             # largest gain over the rule for s, by search over the whole schedule
    r = A['r']; m = np.linspace(A0 + .02, B0, 200001); _, x, z = alloc(m, *r.sol(m)); new = m + np.log(1 - d / x) / K; worst = 0.
    for s in np.linspace(new[0], new[-1], 42)[1:-1]:
        i = np.searchsorted(new, s); v = np.log(x - d) - (z / np.exp(s))**K / K; worst = max(worst, abs(v.max() - v[i - 1:i + 1].max()))
    return worst
def losses(tol, panels, full=False):
    e = Economy(tol, panels); g = e.solve(.5); A = e.at(lambda o: o['G'] - .2 * o['Y'], np.log(.5), np.log(4.), g); w0 = e.unadjusted(A, 1e-13); out = []
    base = max(abs(w0[0] - A['W']), abs(w0[1] - A['G']))
    if not base < 1e-9: raise SystemExit('FAILED: initial optimum not reproduced')
    for D in (.05, .2):
        B = e.at(lambda o: o['G'] - A['G'] - D * A['Y'], np.log(A['q']) - .8, np.log(A['q']), A['r']); d = brentq(lambda v: e.unadjusted(A, v)[1] - B['G'], 1e-8, .6 * alloc(np.array([A0]), *A['r'].sol(np.array([A0])))[1][0], xtol=1e-15)
        W, _, first = e.unadjusted(A, d); C = e.at(lambda o: W - o['W'], np.log(B['q']) - .1, np.log(B['q']) + .001, B['r'])
        if not direct(A, d) < 1e-12: raise SystemExit('FAILED: choice of earnings')
        low = alloc(np.linspace(first, B0, 20001), *A['r'].sol(np.linspace(first, B0, 20001)))[2]
        if not (np.diff(low) > 0).all(): raise SystemExit('FAILED: earnings on the part of the schedule in use')
        out.append((100 * (C['G'] - B['G']) / A['Y'], d / (D * A['Y'])))
    return A, base, out
if __name__ == '__main__':
    A, base, fine = losses(1e-10, 600); coarse = losses(1e-7, 150)[2]
    s = np.interp([.05, .25, .5, .75, .95, .99], F(np.linspace(A0, B0, 100001)), np.linspace(A0, B0, 100001)); y, x, z = alloc(s, *A['r'].sol(s))
    print('initial wedge by percentile, %, continuum of types:', '  '.join(f'{v:.1f}' for v in 100 * (1 - x * y / z)))
    print(f'initial welfare and revenue reproduced by the schedule: {base < 1e-9}')
    for D, a, b in zip((5, 20), fine, coarse):
        if not abs(a[0] - b[0]) < 1e-5: raise SystemExit('FAILED: accuracy')
        print(f'needs up by {D}% of output: transfer falls by {a[1]:.2f} of the increase; loss {a[0]:.5f}% of output ({a[0] / D * 100:.2f}% of the revenue); coarser grid {b[0]:.5f}%')
        print(D, a, b, base, file=sys.stderr)
