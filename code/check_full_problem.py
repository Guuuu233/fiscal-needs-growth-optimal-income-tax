"""Cross-check of Theorem 1 on the full problem with finitely many types: incentive constraints in both
directions, arbitrary welfare weights, solved as a conic program (clarabel). Floating point.

Utility: u'(c) = c^(-g) (T' = 1/g) or u'(c) = (b-c)^(1/a) (T' = -a). Each case draws 2 to 7 types, their shares,
weights, e and two levels of G, and compares the change in ln[1/(1-t)] with the sign given by Theorem 1.
The number of draws is fixed. A draw is dropped when a solution is within a preset distance of zero earnings,
zero consumption or the bliss point, where 1/u' is computed inaccurately, or when the solver does not converge.
Usage: python3 check_full_problem.py [block ...]   blocks 1-6, 10,000 draws each (default: all).
Standard output holds only the verdicts and is the same on every machine; counts and extreme values, which can
differ in the last digits, go to standard error. Exit code 0 only if every verdict is yes."""
import sys
import clarabel
import numpy as np
from scipy import sparse
DRAWS = 10000; TOL = 5e-3
def solve(n, f, s, e, G, ut):
    m = len(n); K = 1 + 1 / e; U, Y, H, C = [lambda i, o=o: o * m + i for o in range(4)]; rows, b, cones = [], [], []
    def row(d, rhs): rows.append(d); b.append(rhs)                         # rhs - A x in the cone
    for i in range(m - 1):
        r = (n[i] / n[i + 1])**K
        row({U(i + 1): -1, U(i): 1, Y(i): (1 - r) / K}, 0.); row({U(i): -1, U(i + 1): 1, Y(i + 1): (1 - 1 / r) / K}, 0.)   # down, up
    row({**{H(i): -f[i] * n[i] for i in range(m)}, **{C(i): f[i] for i in range(m)}}, -G); cones.append(clarabel.NonnegativeConeT(len(rows)))
    for i in range(m):                                                     # labour h <= y^(1/K); utility of consumption
        row({Y(i): -1}, 0.); row({}, 1.); row({H(i): -1}, 0.); cones.append(clarabel.PowerConeT(1 / K)); kind, p = ut
        if kind == 'crra': row({C(i): -1}, 0.); row({U(i): p - 1, Y(i): (p - 1) / K}, 0.); row({}, 1.); cones.append(clarabel.PowerConeT((p - 1) / p))
        else: q = 1 + 1 / p[0]; row({U(i): q, Y(i): q / K}, 0.); row({}, 1.); row({C(i): 1}, p[1]); cones.append(clarabel.PowerConeT(1 / q))
    A = sparse.lil_matrix((len(rows), 4 * m))
    for j, d in enumerate(rows):
        for k, v in d.items(): A[j, k] = v
    c = np.zeros(4 * m); c[:m] = -s * f; st = clarabel.DefaultSettings(); st.verbose = False; st.max_threads = 1; st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = 1e-11; st.max_iter = 400
    r = clarabel.DefaultSolver(sparse.csc_matrix((4 * m, 4 * m)), c, sparse.csc_matrix(A), np.array(b), cones, st).solve(); x = np.array(r.x)
    if 'Solved' not in str(r.status): return None
    y, cc, z = x[m:2 * m], np.maximum(x[3 * m:], 1e-9), n * x[2 * m:3 * m]
    if ut[0] != 'crra' and cc.max() >= ut[1][1]: return None
    X = cc**ut[1] if ut[0] == 'crra' else (ut[1][1] - cc)**(-1 / ut[1][0]); return 1 - X * y / z, x[:m], cc, z, X
def block(b):
    rng = np.random.default_rng(b); S = {}
    for _ in range(DRAWS):
        m = rng.integers(2, 8); n = np.sort(np.exp(rng.uniform(0, rng.uniform(.3, 2.5), m))); f = rng.dirichlet(np.ones(m) * rng.choice([.3, 1, 3])); f = np.maximum(f, 1e-3); f /= f.sum()
        s = rng.exponential(size=m) * np.exp(rng.uniform(-3, 3) * np.linspace(0, 1, m)); e = rng.choice([.3, .5, 1, 2.]); kind = rng.choice(['up', 'eq', 'dn']); w = rng.uniform(size=5); mean = n @ f
        if kind == 'up': ut = ('crra', 1.2 + 3.8 * w[1]) if w[0] < .7 else ('sat', (e * (.2 + .7 * w[1]), (1 + 2 * w[2]) * mean))
        else: ut = ('sat', (e if kind == 'eq' else e * (1.2 + 1.8 * w[1]), (1 + 2 * w[2]) * mean))
        if np.diff(n).min() < .01: continue
        g0 = (-.1 + .4 * w[3]) * mean; A = solve(n, f, s, e, g0, ut); B = solve(n, f, s, e, g0 + (.03 + .27 * w[4]) * mean, ut)
        if A is None or B is None or min(A[2].min(), A[3].min(), B[3].min(), B[2].min()) < 1e-3 or max(A[0].max(), B[0].max()) > .995: continue
        if ut[0] == 'sat' and max(A[2].max(), B[2].max()) > .99 * ut[1][1]: continue
        d = np.log((1 - A[0]) / (1 - B[0])); q = (f @ A[4]) / (f @ s); M = np.cumsum(((A[4] - q * s) * f)[::-1])[::-1][1:]
        r = S.setdefault(kind, [0, 9., -9., 9., 0, 0]); r[0] += 1; r[1] = min(r[1], d.min()); r[2] = max(r[2], d.max()); r[3] = min(r[3], (A[1] - B[1]).min()); r[4] += M.min() < -1e-6; r[5] += (np.diff(A[3]) < 1e-5).any()
    ok = True
    for k, name in (('up', "T' > -e: no wedge falls"), ('eq', "T' = -e: no wedge moves"), ('dn', "T' < -e: no wedge rises")):
        r = S[k]; good = r[0] >= 100 and r[3] > 0 and (k == 'dn' or r[1] > -TOL) and (k == 'up' or r[2] < TOL); ok &= bool(good)
        print(f"block {b}, {name}, utility of every type falls: {'yes' if good else 'NO'}"); print(f"block {b} {k}: cases {r[0]}, change in ln[1/(1-t)] from {r[1]:.1e} to {r[2]:.1e}, smallest fall in utility {r[3]:.1e}, some M < 0: {r[4]}, pooling: {r[5]}", file=sys.stderr)
    return ok
if __name__ == '__main__':
    res = [block(int(a)) for a in sys.argv[1:] or range(1, 7)]
    print(f'tolerance {TOL} on ln[1/(1-t)]')
    if not all(res): raise SystemExit('FAILED')
