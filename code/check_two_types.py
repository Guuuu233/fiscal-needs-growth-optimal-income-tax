"""Cross-check of Proposition 4(c) (two types) and of the conditions of Theorem 2 in the examples. Floating
point with 35 digits, not a certificate.

Part 'types': builds the economies in the proof of Proposition 4(c), solves the first-order conditions again
with productivity higher by 1e-5 and reports the change in the wedge of the low type. T(c)/c = al + tau psi(c),
psi logistic. With al = 1, average T' between the two consumption levels is at least 1, so the bound on G/Y in
Theorem 2 holds for every k < 1 and only the level condition fails.
Part 'conditions': average T' between adjacent types and average T over average c in Proposition 3(a).
Usage: python3 check_two_types.py [.5|1|2|conditions ...]   (default: all)
Exit code 0 only if every derivative is positive and the level conditions are as stated."""
import sys
import mpmath as mp
mp.mp.dps = 35; M = mp.mpf; ok = True
def build(e, k, al, mid, steep, tau=M('.02'), dl=M('1e-9'), f2=M('.5')):
    K = 1 + 1 / e; f1 = 1 - f2; th = lambda c: al + tau / (1 + (mid / c)**steep)
    up = lambda c: mp.exp(-(mp.log(c) / al - tau / (al * (al + tau) * steep) * (mp.log(al + (al + tau) * (c / mid)**steep) - mp.log(al + (al + tau) * (1 / mid)**steep))))
    u = lambda a, b: mp.quad(up, [a] + [w for w in (mid * M('.98'), mid, mid * M('1.02')) if a < w < b] + [b])
    z2_ = lambda c, A: (f1 * c + f2) / ((1 - k) * f2) - f1 * A * dl / f2
    H = lambda c: u(c, M(1)) - (f1 * c + f2) / ((1 - k) * f2) / K; a_, b_ = M('.001'), M('.95')
    for _ in range(60):                                     # bisection
        c1 = (a_ + b_) / 2; a_, b_ = (c1, b_) if H(c1) > 0 else (a_, c1)
    A = 1 / up(c1) + f2 / (2 * f1); R_ = lambda c: A**K * (dl / z2_(c, A))**(K - 1)
    c1 = mp.findroot(lambda c: u(c, M(1)) - (z2_(c, A) - R_(c) * dl) / K, (c1, c1 * (1 + M('1e-6'))), solver='secant', tol=1e-20); z2 = z2_(c1, A); R = R_(c1); x1 = 1 / up(c1); M1 = f1 * (A - x1) / (1 - R)
    n1 = A * dl / dl**(1 / K); n2 = z2**(1 - 1 / K); g1 = x1 * f1 + M1; g2 = f2 - M1
    if not (0 < M1 < f2 and 0 < A * dl < z2): raise SystemExit('FAILED: (C.3)')
    Tb = mp.quad(lambda c: mp.diff(lambda v: v * th(v), c) * up(c), [c1, mid * M('.9'), mid, 1]) / u(c1, M(1)); tb = (f1 * th(c1) * c1 + f2 * th(M(1))) / (f1 * c1 + f2)
    def F(a, x0):
        nn = (a * n1, a * n2); RR = (n1 / n2)**K
        def S(C1, C2, L1, L2, q):
            C1, C2, l1, l2 = map(mp.exp, (C1, C2, L1, L2)); y1, y2 = l1**K, l2**K; Z = (nn[0] * l1, nn[1] * l2); X = (1 / up(C1), 1 / up(C2)); m = X[1] * f2 - q * g2
            return [X[0] * f1 + X[1] * f2 - q * (g1 + g2), f1 * (1 - X[0] * y1 / Z[0]) - (y1 - RR * y1) * m / Z[0], 1 - X[1] * y2 / Z[1], u(C1, C2) - (y2 - RR * y1) / K, (f1 * C1 + f2 * C2) / ((1 - k) * (f1 * Z[0] + f2 * Z[1])) - 1]
        r = list(mp.findroot(S, x0, tol=1e-27, maxsteps=60)); return r, 1 - mp.exp(K * r[2]) / up(mp.exp(r[0])) / (nn[0] * mp.exp(r[2]))
    r, t0 = F(M(1), [mp.log(c1), M(0), mp.log(dl) / K, mp.log(z2) / K, M(1)]); _, t1 = F(M('1.00001'), r)
    return c1, t0, (t1 - t0) * 100000, Tb, tb
def types(es):
    global ok
    e = M(es)
    for al, ratios in ((M('.5'), ('1.02', '1.1', '1.4')), (M(1), ('1.1', '1.4'))):
        for ra in ratios:
            k = M(ra) / (1 + e)
            if k >= 1: continue
            mid = M('.997') if ra == '1.02' else max(1 - M('.02') * (M(ra) - 1) / M('.1'), M('.95'))
            c1, t, d, Tb, tb = build(e, k, al, mid, M(6) / (1 - mid)); good = d > 0 and Tb < tb; ok &= bool(good)
            print(f"e = {es}, k(1+e) = {ra}, al = {mp.nstr(al, 2)}: c1 = {mp.nstr(c1, 5)}, wedge {mp.nstr(t, 5)}, dt1/dln a = {mp.nstr(d, 4)}, average T' - average T/average c = {mp.nstr(Tb - tb, 4)}, bound on k holds: {bool(k <= (e + Tb) / (1 + e))}")
def conditions():
    global ok
    f = [M(w) for w in ('.96', '.03', '.01')]; cs = M('1.139')
    for p, c in ((100, ('1.1224438', '1.4245773', '4.1806510')), (40, ('1.1279124', '1.4278439', '4.1839495'))):
        c = [M(w) for w in c]; up = lambda v: (v / cs)**-5 * (1 + (v / cs)**p)**(M(3) / p); T = lambda v: v / (2 + 3 / (1 + (v / cs)**p)); g = [mp.linspace(c[i], c[i + 1], 9) for i in (0, 1)]
        tb = [mp.quad(lambda v: mp.diff(T, v) * up(v), h) / mp.quad(up, h) for h in g]; lev = sum(a * T(b) for a, b in zip(f, c)) / sum(a * b for a, b in zip(f, c)); ok &= bool(tb[0] > lev and tb[0] > tb[1])
        print(f"Proposition 3(a), p = {p}: average T' {mp.nstr(tb[0], 5)}, {mp.nstr(tb[1], 5)}; average T / average c {mp.nstr(lev, 5)}: level condition holds, monotone condition fails")
if __name__ == '__main__':
    for a in sys.argv[1:] or ['.5', '1', '2', 'conditions']: conditions() if a == 'conditions' else types(a)
    if not ok: raise SystemExit('FAILED')
