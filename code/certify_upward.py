"""The highest type can have a negative wedge when welfare weights rise steeply with the wage (Section 3).
Interval arithmetic of mpmath; the example is due to ChatGPT (GPT-6.2).

u = ln c, e = 1, wages 1 and 2 in equal numbers, q s = (.4614, 2.6393). Suppose that only the constraint that keeps
type 1 from choosing the bundle of type 2 binds, with multiplier m. The first-order conditions give
  c1 = .4614 + 2m,  c2 = 2.6393 - 2m,  z1 = 1/c1,  z2 = 1/(c2/4 - 3m/2),
and m solves H(m) = ln c1 - z1^2/2 - ln c2 + z2^2/2 = 0. A sign change of H encloses a root. If m > 0 and the other
constraint is slack, concavity makes this allocation the optimum for its own G.
Exit code 0 only if verified."""
import mpmath as mp
mp.mp.dps = 30; mp.iv.dps = 30; I = mp.iv.mpf
def allocation(m): c1, c2 = I('.4614') + 2 * m, I('2.6393') - 2 * m; return c1, c2, 1 / c1, 1 / (c2 / 4 - 3 * m / 2)
def H(m): c1, c2, z1, z2 = allocation(m); return mp.iv.log(c1) - z1**2 / 2 - mp.iv.log(c2) + z2**2 / 2
def need(ok, what):
    if not ok: raise SystemExit('FAILED: ' + what)
lo, hi = mp.mpf('.09'), mp.mpf('.12'); need(H(I(lo)).b < 0 < H(I(hi)).a, 'sign change')
while hi - lo > mp.mpf('1e-15'):
    x = (lo + hi) / 2
    if H(I(x)).b < 0: lo = x
    else: need(H(I(x)).a > 0, 'bisection'); hi = x
m = I([lo, hi]); c1, c2, z1, z2 = allocation(m); t2 = 1 - c2 * z2 / 4; slack = mp.iv.log(c2) - z2**2 / 8 - mp.iv.log(c1) + z1**2 / 8; G = (z1 + z2 - c1 - c2) / 2
need(m.a > 0, 'positive multiplier'); need(z1.a > 0 and z2.a > z1.b, 'increasing earnings'); need(slack.a > 0, 'slack downward constraint'); need(t2.b < 0, 'negative wedge of the highest type')
s = lambda v, d=8: mp.nstr(mp.mpf(v.mid), d)
print(f'verified: multiplier {s(m)}, c = {s(c1)}, {s(c2)}, z = {s(z1)}, {s(z2)}, G = {s(G)}; slack of the downward constraint {s(slack, 5)}')
print(f'wedges: type 1 zero, type 2 {s(t2)}')
