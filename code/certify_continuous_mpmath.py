"""Second certificate for the example with a continuum of types (Proposition 3(b)).

Uses only the interval arithmetic of mpmath and shares no code with certify_continuous.py. Taylor
coefficients are generated one order at a time by recurrences on a small expression tape.

Economy: s = ln n uniform on [0, 7/2]; u(c) = ln c - 8/c; c = 2 at the lowest wage; t(s) = .4 sin(pi s / 3.5).
Claims checked:  (i) 0 <= t < 1, z increasing, all welfare weights positive;
                 (ii) the 2 x 2 system for (w(n0), -dln q/dln a) is nonsingular;
                 (iii) dln[1/(1-t)]/dln a > 0 on the block of types reported, G/Y fixed.
Usage: python3 certify_continuous_mpmath.py [e ...]     e = .5 and/or .3 (default: both)
Exit code 0 only if every claim is verified."""
import sys
import mpmath as mp
iv = mp.iv; mp.mp.dps = iv.dps = 34
ORD, STEPS = 12, 280
def fail(m): print('FAILED:', m); sys.exit(1)
def need(ok, m):
    if not ok: fail(m)
I = iv.mpf
def span(a, b): return I([min(a.a, b.a), max(a.b, b.b)])
def ball(c, r): return I([c.a - r, c.b + r])
def inside(x, y): return y.a < x.a and x.b < y.b
def top(x): return max(abs(x.a), abs(x.b))

class S:                                          # truncated power series, extended one order at a time
    def __init__(self, rule): self.c, self.rule = [], rule
    def upto(self, k):
        while len(self.c) <= k: self.c.append(self.rule(len(self.c)))
        return self.c[k]
    def __getitem__(self, k): return self.upto(k)
    def __add__(self, o): o = lift(o); return S(lambda k: self[k] + o[k])
    __radd__ = __add__
    def __sub__(self, o): o = lift(o); return S(lambda k: self[k] - o[k])
    def __rsub__(self, o): return lift(o) - self
    def __mul__(self, o):
        if not isinstance(o, S): return S(lambda k: self[k] * o)
        return S(lambda k: sum((self[i] * o[k - i] for i in range(k + 1)), I(0)))
    __rmul__ = __mul__
    def __truediv__(self, o):
        if not isinstance(o, S): return S(lambda k: self[k] / o)
        r = S(None); r.rule = lambda k: (self[k] - sum((r.c[j] * o[k - j] for j in range(k)), I(0))) / o[0]
        return r
    def __rtruediv__(self, o): return lift(o) / self
def lift(v): return v if isinstance(v, S) else S(lambda k: I(v) if k == 0 else I(0))
def sexp(a):
    r = S(None); r.rule = lambda k: iv.exp(a[0]) if k == 0 else sum((j * a[j] * r.c[k - j] for j in range(1, k + 1)), I(0)) / k
    return r
def slog(a):
    r = S(None); r.rule = lambda k: iv.log(a[0]) if k == 0 else (a[k] - sum((j * r.c[j] * a[k - j] for j in range(1, k)), I(0)) / k) / a[0]
    return r
def integral(f, y0): return S(lambda k: y0 if k == 0 else f(k - 1) / k)

class Economy:
    def __init__(self, e):
        self.e = I(e); self.K = 1 + 1 / self.e; self.S = I(7) / 2; self.D = I(8); self.T = I('.4'); self.om = iv.pi / self.S
    def base(self, s0, L0):                       # series in s - s0 of every coefficient, ln c(s0) = L0
        e, K, D, om = self.e, self.K, self.D, self.om; a0 = om * s0; f = [I(1)]
        for k in range(1, ORD + 2): f.append(f[-1] * om / k)
        cyc = lambda j: (iv.sin(a0), iv.cos(a0), -iv.sin(a0), -iv.cos(a0))[j % 4]
        t = S(lambda k: self.T * f[k] * cyc(k)); dt = S(lambda k: (k + 1) * t[k + 1]); m = 1 - t
        s = S(lambda k: s0 if k == 0 else I(1 if k == 1 else 0)); L = S(None)
        c = sexp(L_ := S(lambda k: L[k])); g = c + D; ga = 1 + (1 / g) * D; lnx = 2 * L_ - slog(g); x = sexp(lnx)
        ln_l = (s + slog(m) - lnx) * e; l = sexp(ln_l); z = sexp(s + ln_l); y = sexp(ln_l * K); num = m * (1 + e) - dt * e
        Lp = z * num / (c + (z * m) * ga * e); L.rule = lambda k: L0 if k == 0 else Lp[k - 1] / k
        B = c / ga / x; Tc = c / ga; Dt = B + (y * m) * e; tM = m * K / x; w = x + (x / K) * (dt / (m * m) + t / m * ga * Lp)
        a1 = 1 / Dt; a2 = (y * tM) * (-e) / Dt; a3 = B / Dt
        return dict(L=L, c=c, z=z, x=x, m=m, num=num, w=w, Dt=Dt, Tc=Tc, a=(a1, a2, a3), b=(m * a1, m * a2 + tM, m * a3), wy=y * (-(1 + e)))
    def linear(self, A, Y0, src):                 # (w, N, P, Q); P - k Q is the resource balance; src = (eps, growth)
        w, N = S(None), S(None); a, b = A['a'], A['b']
        xi = a[0] * w + a[1] * N + a[2] * src[1]; eta = b[0] * w + b[1] * N + b[2] * src[1]
        dw = A['wy'] * eta; dN = A['w'] * src[0] - A['x'] * xi; dQ = A['z'] * eta * self.e; dP = dQ + A['Tc'] * xi + (A['c'] - A['Tc']) * src[1]
        w.rule = lambda k: Y0[0] if k == 0 else dw[k - 1] / k; N.rule = lambda k: Y0[1] if k == 0 else dN[k - 1] / k
        return [w, N, integral(lambda k: dP[k], Y0[2]), integral(lambda k: dQ[k], Y0[3])], xi - eta

def horner(cs, h):
    r = I(0)
    for v in reversed(cs): r = r * h + v
    return r
def value(f, F, h, n=ORD): return horner([f[j] for j in range(n)], h) + F[n] * h**n
def rng(f, F, X, n=5): return horner([f[j] for j in range(n)], X) + F[n] * X**n

def certify(es):
    E = Economy(es); h = E.S / STEPS; X = I([0, h.b]); L = iv.log(I(2)); segs = []; C = Z = I(0); lo = {}
    for i in range(STEPS):
        s0 = h * i; sb = span(s0, s0 + h); r = mp.mpf('1e-3')
        for _ in range(30):
            box = ball(span(L, L + h), r); new = L + X * (E.base(sb, box)['L'][1])
            if inside(new, box): break
            r *= 2
        else: fail('a priori enclosure of c')
        A, Ab = E.base(s0, L), E.base(sb, new)
        for k in ('num', 'm', 'w', 'Dt'):
            v = rng(A[k], Ab[k], X); need(v.a > 0, f'{k} > 0 on step {i}'); lo[k] = min(lo.get(k, v.a), v.a)
        C += value(integral(lambda j, q=A['c']: q[j], I(0)), integral(lambda j, q=Ab['c']: q[j], I(0)), h)
        Z += value(integral(lambda j, q=A['z']: q[j], I(0)), integral(lambda j, q=Ab['z']: q[j], I(0)), h)
        L = value(A['L'], Ab['L'], h); segs.append((s0, A, Ab))
    k = 1 - C / Z; need(k.a > 0 and k.b < 1, '0 < G/Y < 1')
    def run(Y, src, rec=None):
        for s0, A, Ab in segs:
            W = [ball(v, mp.mpf('1e-28')) for v in Y]
            for _ in range(80):
                ser, _d = E.linear(Ab, W, src); new = [Y[j] + X * ser[j][1] for j in range(4)]
                if all(inside(new[j], W[j]) for j in range(4)): break
                W = [ball(new[j], top(new[j] - Y[j]) / 10 + mp.mpf('1e-28')) for j in range(4)]
            else: fail('a priori enclosure of (w, N)')
            f, d = E.linear(A, Y, src); F, D = E.linear(Ab, new, src)
            if rec is not None: rec.append(rng(d, D, X, 8))
            Y = [value(f[j], F[j], h) for j in range(4)]
        return Y
    o, n = I(1), I(0); Y1 = run([o, n, n, n], (n, n)); Y2 = run([n] * 4, (o, n)); Y3 = run([n] * 4, (n, o)); R = lambda Y: Y[2] - k * Y[3]
    det = Y1[1] * R(Y2) - Y2[1] * R(Y1); need(det.a > 0 or det.b < 0, 'nonsingular linear system')
    w0 = (Y2[1] * R(Y3) - Y3[1] * R(Y2)) / det; eps = (Y3[1] * R(Y1) - Y1[1] * R(Y3)) / det; rec = []; run([w0, n, n, n], (eps, o), rec)
    first = next((i for i, d in enumerate(rec) if d.a > 0), None); need(first is not None, 'a block with rising rates'); last = first
    while rec[last + 1].a > 0: last += 1
    f = lambda v, d=6: mp.nstr(mp.mpf(v), d); wages = [mp.exp(mp.mpf('3.5') * j / STEPS) for j in (first, last + 1)]
    print(f'e = {es}: verified 0 <= t < 1, z increasing, weights positive (q s >= {f(lo["w"], 4)}); G/Y = {f(k.mid, 8)}')
    print(f'  determinant {f(det.mid, 6)}, -dln q/dln a = {f(eps.mid, 8)}')
    print(f'  dln[1/(1-t)]/dln a > 0 for every wage in [{int(mp.ceil(wages[0] * 10000)) / 10000:.4f}, {int(mp.floor(wages[1] * 10000)) / 10000:.4f}], at least {1000 * (last + 1 - first) // STEPS / 10:.1f}% of types')
if __name__ == '__main__':
    for a in sys.argv[1:] or ['.5', '.3']: certify(a)
