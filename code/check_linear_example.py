"""Optimal linear and nonlinear taxes in the two-type CRRA economy of Section 3 (40 digits, not a certificate).
CRRA 2.703, e = .405, utilitarian; 2.68% of the population earn a wage 26.42 times that of the rest, mean wage 1."""
import mpmath as mp
mp.mp.dps = 40; M = mp.mpf
e, g, p, h = map(M, ('.405', '2.703', '.0268', '26.42')); K = 1 + 1 / e; n = [1 / (1 - p + p * h), h / (1 - p + p * h)]; f = [1 - p, p]; R = (n[0] / n[1])**K
u = lambda c: c**(1 - g) / (1 - g); up = lambda c: c**-g
def welfare(t, G, x0):                                        # linear tax t, transfer A
    F = lambda A, a, b: [t * (f[0] * n[0] * a + f[1] * n[1] * b) - A - G] + [(1 - t) * w * up(A + (1 - t) * w * l) - l**(1 / e) for w, l in ((n[0], a), (n[1], b))]
    v = tuple(mp.findroot(F, x0)); return sum(k * (u(v[0] + (1 - t) * w * l) - l**K / K) for k, w, l in zip(f, n, v[1:])), v
def linear(G):
    x = (M('.2'), M('.7'), M('.7')); vals = []
    for i in range(4, 39): W, x = welfare(M(i) / 40, G, x); vals.append((W, M(i) / 40, x))
    _, t, x = max(vals, key=lambda r: r[0]); d = lambda s: mp.diff(lambda v: welfare(v, G, x)[0], s); return mp.findroot(d, t)
def nonlinear(G, x0):
    def F(c1, c2, l1, l2):
        x = [1 / up(c1), 1 / up(c2)]; q = f[0] * x[0] + f[1] * x[1]; m = f[1] * (x[1] - q)
        return [f[0] * (n[0] * l1 - c1) + f[1] * (n[1] * l2 - c2) - G, n[1] * l2 - x[1] * l2**K, u(c2) - l2**K / K - u(c1) + R * l1**K / K, f[0] * (n[0] * l1 - x[0] * l1**K) - m * l1**K * (1 - R)]
    v = tuple(mp.findroot(F, x0)); return v, 1 - v[2]**(1 / e) / (up(v[0]) * n[0])
v = (M('.5'), M(3), M('.8'), M('.8')); a = []; b = []
for G in (M(0), M('.03'), M('.1')):
    a.append(linear(G)); v, t = nonlinear(G, v); b.append(t); print(f'G = {mp.nstr(G, 2)}: optimal linear rate {mp.nstr(a[-1], 5)}, optimal nonlinear tax, wedge of the low type {mp.nstr(t, 5)}')
if not (a[0] > a[1] > a[2] and b[0] < b[1] < b[2]): raise SystemExit('FAILED')
