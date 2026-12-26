"""Numerical illustration (Section 6): Table 1 and the data of Figure 2. Floating point, not part of any proof.

Wages: ln n = N(0, .25) + Exp(2), cut at the 1st and the 99.99th percentile, 400 types equally spaced in logs.
Utilitarian weights. The concave program in (U_1, y) is solved by Newton's method, pooling adjacent types when
earnings would fall. Utility: T(c) = B0 x^(BE+1) with x = 1/u'; CRRA s: B0 = 1/s, BE = 1/s-1. A constant
added to consumption is a constant added to G.
Usage: python3 illustration.py [table|growth|figure ...]   (default: all three)
       python3 illustration.py figure --save FILE   also writes the data of Figure 2"""
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm
J = 400
def wages(sd=.5, al=2., lo=.01, hi=1e-4):
    cdf = lambda x: norm.cdf(x / sd) - np.exp(-al * x + (al * sd)**2 / 2 + norm.logcdf(x / sd - al * sd))
    a, b = brentq(lambda x: cdf(x) - lo, -8, 14), brentq(lambda x: cdf(x) - 1 + hi, -8, 14)
    x = np.linspace(a, b, J); h = x[1] - x[0]; p = np.diff(cdf(np.append(x - h / 2, b + h / 2))); p /= p.sum()
    return np.exp(x), p, np.cumsum(p) - p / 2
class Pref:                                                   # x -> consumption, utility level u and inverse
    def __init__(s, b0, be): s.b0, s.be = b0, be
    def x(s, u): return np.exp(u / s.b0) if abs(s.be) < 1e-12 else (s.be * u / s.b0)**(1 / s.be)
    def u(s, x): return s.b0 * np.log(x) if abs(s.be) < 1e-12 else s.b0 * x**s.be / s.be
    def c(s, x): return s.b0 * np.log(x) if abs(s.be + 1) < 1e-12 else s.b0 * x**(s.be + 1) / (s.be + 1)
crra = lambda s: Pref(1 / s, 1 / s - 1)
def core(n, p, P, e, q, g, th=None):
    k = 1 + 1 / e; m = g.max() + 1; first = np.array([np.where(g == i)[0][0] for i in range(m)])
    D = np.zeros((J, m)); D[np.arange(J), g] = (n[first][g] / n)**k; ph = np.append(1 - (n[:-1] / n[1:])**k, 0.)
    Au = np.hstack([np.ones((J, 1)), np.tril(np.ones((J, J)), -1) * ph / k @ D]); Aa = Au + np.hstack([np.zeros((J, 1)), D / k])
    if th is None:
        U1 = P.u(1 / q); y0 = np.full(m, .5)
        if P.be < 0: U1 -= (Au[:, 1:] @ y0).max() + y0.max()
        th = np.append(U1, y0)
    def parts(th):
        y = D @ th[1:]; v = Aa @ th
        if (th[1:] <= 0).any() or (abs(P.be) > 1e-12 and (P.be * v <= 0).any()): return None
        x = P.x(v); return y, x, (p * (q * (Au @ th) + n * y**(1 / k) - P.c(x))).sum()
    r = parts(th)
    for _ in range(400):
        y, x, f = r; dx = x / (P.b0 * x**P.be); mp_ = p * n / k * y**(1 / k - 1); gr = Au.T @ (p * q) - Aa.T @ (p * x); gr[1:] += D.T @ mp_
        H = -(Aa.T * (p * dx)) @ Aa; H[1:, 1:] += (D.T * (mp_ * (1 / k - 1) / y)) @ D; st = np.linalg.solve(-H, gr); t = 1.; neg = st[1:] < 0
        if neg.any(): t = min(1., .95 * np.min(-th[1:][neg] / st[1:][neg]))
        while t > 1e-14:
            new = parts(th + t * st)
            if new is not None and new[2] >= f + 1e-4 * t * (gr @ st) - 1e-13 * (1 + abs(f)): break
            t /= 2
        th = th + t * st; r = new
        if t == 1. and np.abs(st[1:] / th[1:]).max() < 1e-11: break
    y, x, _ = r; z = n * y**(1 / k); return dict(th=th, y=y, x=x, z=z, c=P.c(x), U=Au @ th, t=1 - x * y / z, Y=(p * z).sum(), G=(p * (z - P.c(x))).sum(), q=q, g=g)
def solve(n, p, P, e, q):
    g = np.arange(J)
    while True:
        o = core(n, p, P, e, q, g); zg = np.array([o['z'][g == i][0] for i in range(g.max() + 1)]); v = np.diff(zg) < -1e-13 * zg[1:]
        if not v.any(): return o
        g = np.concatenate([[0], np.cumsum(~v)])[g]
def at(n, p, P, e, target, lo=-9., hi=3.):                      # target(o) = 0, increasing in the surplus; q = exp(.)
    q = brentq(lambda s: target(solve(n, p, P, e, np.exp(s))), lo, hi, xtol=1e-11); return solve(n, p, P, e, np.exp(q))
PCT = (.05, .25, .5, .75, .95, .99)
def pick(F, v): return [float(v[np.searchsorted(F, a)]) for a in PCT]
fmt = lambda v, d=1: '  '.join(f'{a:+.{d}f}' if d == 2 else f'{a:.{d}f}' for a in v)
def pair(n, p, P, e, k, dk):
    A = at(n, p, P, e, lambda o: o['G'] - k * o['Y']); B = at(n, p, P, e, lambda o: o['G'] - A['G'] - dk * A['Y']); return A, B
def table():
    n, p, F = wages(); print('G/Y = .2, G raised by 5% of initial output. Percentiles', PCT)
    for s, e in ((1., .3), (1., .5), (2., .3), (2., .5)):
        A, B = pair(n, p, crra(s), e, .2, .05); tr = lambda o: (o['c'] - o['z'])[0]
        print(f"CRRA {s:g}, e = {e:g}: wedge, % {fmt(pick(F, 100 * A['t']))} | change, points {fmt(pick(F, 100 * (B['t'] - A['t'])), 2)} | cut in the transfer to type 1 / dG {(tr(A) - tr(B)) / (.05 * A['Y']):.2f}; every wedge up: {bool((B['t'][:-1] > A['t'][:-1]).all())}")
def growth():                                                 # subsistence consumption, by the scaling of Proposition 2
    n, p, F = wages(); k = .2; print('Subsistence = 1/4 of initial mean consumption, G/Y = .2, productivity x 2.5')
    for s, e in ((1., .3), (1., .5), (2., .3), (2., .5)):
        P = crra(s)
        A = at(n, p, P, e, lambda o: o['G'] - k * o['Y'] - .25 * (1 - k) * o['Y']); cb = .25 * (1 - k) * A['Y']; mu = 2.5**((1 + e) / (1 + s * e)); B = at(n, p, P, e, lambda o: o['G'] - k * o['Y'] - cb / mu)
        print(f"CRRA {s:g} above subsistence, e = {e:g}: wedge, % {fmt(pick(F, 100 * A['t']))} | change, points {fmt(pick(F, 100 * (B['t'] - A['t'])), 2)}")
def figure(save=None):                                       # T = a (b - c); consumption is measured from the bliss point b
    n, p, F = wages(); out = [F]; e = .3; r = None
    for tag, a in (("T'+e > 0: logarithmic utility", None), ("T'+e = 0: u'(c) = (b-c)^(1/.3)", .3), ("T'+e < 0: quadratic utility", 1.)):
        P = crra(1.) if a is None else Pref(a, -1 - a)
        if a is None: A, B = pair(n, p, P, e, .2, .05)
        elif r is None:                                       # here (b - mean c)/Y does not depend on G; b then gives G/Y = .2
            A = solve(n, p, P, e, 1.); r = A['G'] / A['Y'] - 1; B = at(n, p, P, e, lambda o: o['G'] - A['G'] - .05 * A['Y'], -2., 2.)
        else: A, B = pair(n, p, P, e, 1 + r, .05)             # same ratio (b - mean c)/Y as in the case above
        d = 100 * (B['t'] - A['t']); out += [100 * A['t'], d]
        print(f"{tag}, e = .3: wedge, % {fmt(pick(F, 100 * A['t']))} | change, points {fmt([abs(v) if abs(v) < .005 else v for v in pick(F, d)], 2)}")
    print(f'mean consumption is {100 * .8 / (.8 + r):.0f}% of the bliss point in the last two cases')
    if save: np.savetxt(save, np.round(np.column_stack(out), 4) + 0., fmt='%.4f')
if __name__ == '__main__':
    a = sys.argv[1:]; save = None
    if '--save' in a: i = a.index('--save'); save = a[i + 1]; del a[i:i + 2]
    for v in a or ['table', 'growth', 'figure']: print('==', v); figure(save) if v == 'figure' else dict(table=table, growth=growth)[v]()
