# tz_numbers.py: recomputes every number printed in the paper "Bayesian versus Strassen and the Riemann Hypothesis" (N. G. Polson and V. Sokolov, 2026) and in the electronic chapter on Strassen's spectrum in Volume III of Computing the Riemann Hypothesis, one line per identifier of the paper's list of numbers (A-n, B-n, Q-n, C-n).
# Nothing is read from other scripts or from the preprint it discusses. Closed forms, fixed point iterations, exact integer arithmetic and one sieve (B-68, primes up to 2e7, numpy).
# Run: python3 -I code/tz_numbers.py [--nmax N] > tz_numbers.out   (needs numpy)
import argparse, math
from fractions import Fraction
import numpy as np

ap = argparse.ArgumentParser(); ap.add_argument('--nmax', type=int, default=20_000_000)
args = ap.parse_args()
ln = math.log
LN10 = ln(10.0)

def out(tag, *vals):
    print(tag + ': ' + '; '.join(vals))

def h1_threshold(delta, q, xi=None, A='sqrt', d=1, floor=False):
    """L = ln m solving xi L = ln(A(L) ln q / d), by fixed point iteration (a contraction at the root)."""
    xi = delta / 1000.0 if xi is None else xi
    L = 10.0 / xi
    for _ in range(500):
        a = math.sqrt(L) if A == 'sqrt' else ln(L)
        if floor:
            a = math.floor(a)
        L_new = ln(a * ln(q) / d) / xi
        if abs(L_new - L) < 1e-9 * L:
            L = L_new
            break
        L = L_new
    return L, L / LN10, L / LN10 / (0.5 - delta)

# A-1, B-13, B-14, B-15: the heuristic threshold at the top of the preprint's range of delta
for tag, q in (('A-1/B-13/B-15', 5), ('B-14', 101)):
    L, lm, lx = h1_threshold(1e-3, q)
    Lf, lmf, lxf = h1_threshold(1e-3, q, floor=True)
    out(tag + ' (delta 1e-3, xi 1e-6, q %d, d 1)' % q, 'L = %.6e' % L, 'log10 m = %.6e' % lm, 'log10 X0 = %.6e' % lx, 'with floor(sqrt L): L = %.6e, log10 X0 = %.6e' % (Lf, lxf))
for delta in (1e-4, 1e-5, 1e-6):
    L, lm, lx = h1_threshold(delta, 5)
    out('A-1 smaller delta %.0e, q 5' % delta, 'L = %.4e' % L, 'log10 X0 = %.4e' % lx)
# the same comparison at q = 1009 and q = 131 (the proof of the preprint's Theorem 20.1 works under q >= 1000; its explicit uses need q > 128), for the
# preprint's margin xi = delta/1000 and for the larger margins delta/20 and delta/15 that its budgets allow
for q in (1009, 131):
    for div in (1000.0, 20.0, 15.0):
        L, lm, lx = h1_threshold(1e-3, q, xi=1e-3 / div)
        Lf, lmf, lxf = h1_threshold(1e-3, q, xi=1e-3 / div, floor=True)
        out('Q-%d-%d (delta 1e-3, xi delta/%d, q %d)' % (q, div, div, q), 'L = %.6e' % L, 'log10 m = %.6e' % lm, 'log10 X0 = %.6e' % lx, 'with floor: log10 X0 = %.6e' % lxf)
    Delta_q = 0.5 * (3 / math.sqrt(10) - 2 / math.sqrt(5)) * ln(q) / 100
    out('Q-%d c0' % q, 'c0 = %.6e, 1/c0 = %.2f, (1/c0)^2 = %.6e, log10 X0 at that log m and delta 1e-3 = %.6e' % (Delta_q, 1 / Delta_q, (1 / Delta_q) ** 2, (1 / Delta_q) ** 2 / LN10 / 0.499))

# A-2, B-21, B-23: the budgets of Section 5.4 with xi = c delta
for delta in (1e-3, 1e-6):
    out('A-2/B-21 (delta %.0e)' % delta, 'c < 1/(12.5(1-2delta)) = %.6f' % (1 / (12.5 * (1 - 2 * delta))), 'c < 1/(15(1-2delta)) = %.6f' % (1 / (15 * (1 - 2 * delta))), 'xi bounds %.4e, %.4e' % (delta / (12.5 * (1 - 2 * delta)), delta / (15 * (1 - 2 * delta))))
for c in (Fraction(1, 10), Fraction(1, 20)):
    d0 = Fraction(1, 1000)
    lhs60 = (2 + 60 * c * d0) * (Fraction(1, 2) - d0)
    lhs50 = (2 + 50 * c * d0) * (Fraction(1, 2) - d0)
    out('A-2/B-21 c = %s at delta 1e-3' % c, '(2+50xi)(1/2-delta) = %.9f' % float(lhs50), '(2+60xi)(1/2-delta) = %.9f' % float(lhs60), 'both < 1: %s' % (lhs50 < 1 and lhs60 < 1))
out('B-23', '6/a at delta 1e-3 = %.4f (xi < 6 delta / a)' % (6 / (0.5 - 1e-3)))

# B-1 to B-12, B-16, B-17, B-56, B-57: the illustrative table outside the preprint's range
rows = {}
for q in (5, 101):
    for delta in (0.05, 0.1, 0.2):
        for A in ('sqrt', 'log'):
            L, lm, lx = h1_threshold(delta, q, A=A)
            rows[(q, delta, A)] = (L, lm, lx)
ids = iter(range(1, 13))
for q in (5, 101):
    for delta in (0.05, 0.1, 0.2):
        for A in ('sqrt', 'log'):
            L, lm, lx = rows[(q, delta, A)]
            out('B-%d (q %d, delta %.2f, A = %s L)' % (next(ids), q, delta, 'sqrt' if A == 'sqrt' else 'ln'), 'L = %.6g' % L, 'log10 m = %.6g' % lm, 'log10 X0 = %.6g' % lx)
out('B-16', 'B-3/B-4 = %.4f' % (rows[(5, 0.1, 'sqrt')][2] / rows[(5, 0.1, 'log')][2]), 'log/sqrt ratios: ' + ', '.join('%.3f' % (rows[(q, dl, 'log')][2] / rows[(q, dl, 'sqrt')][2]) for q in (5, 101) for dl in (0.05, 0.1, 0.2)))
out('B-17', 'q 101 / q 5 at delta 0.1: %.4f' % (rows[(101, 0.1, 'sqrt')][2] / rows[(5, 0.1, 'sqrt')][2]), 'at delta 0.05: %.4f' % (rows[(101, 0.05, 'sqrt')][2] / rows[(5, 0.05, 'sqrt')][2]))
out('B-56/B-57 (q 5, A = sqrt L)', ', '.join('delta %.2f: log10 m %.6g, log10 X %.6g' % (dl, rows[(5, dl, 'sqrt')][1], rows[(5, dl, 'sqrt')][2]) for dl in (0.05, 0.1, 0.2)))
grid = np.linspace(0.01, 0.49, 961)
vals = np.array([h1_threshold(float(dl), 5)[2] for dl in grid])
i = int(np.argmin(vals))
out('B-58', 'min over delta in [0.01, 0.49] of log10 X0 = %.6g at delta = %.4f' % (vals[i], grid[i]))
L59, lm59, lx59 = h1_threshold(0.1, 5, xi=0.1)
out('B-59', 'xi = delta = 0.1: L = %.4f, log10 X = %.4f, ratio B-3 / this = %.1f' % (L59, lx59, rows[(5, 0.1, 'sqrt')][2] / lx59))
L22, lm22, lx22 = h1_threshold(1e-3, 5, xi=1e-3 / 20)
out('B-22', 'xi = delta/20, delta 1e-3, q 5: L = %.6g, log10 X0 = %.6g' % (L22, lx22))

# A-8, B-18 to B-20: Delta of Theorem 5.6 and c0
Delta = 0.5 * (3 / math.sqrt(10) - 2 / math.sqrt(5))
N = 200000; hstep = 1.0 / N
simpson = sum((1 if k in (0, N) else (4 if k % 2 else 2)) * (1 + (2 + k * hstep) ** 2) ** -1.5 for k in range(N + 1)) * hstep / 3
out('A-8/B-18', 'Delta = (3/sqrt10 - 2/sqrt5)/2 = %.8f' % Delta, 'Simpson check of (1/2) int_2^3 = %.8f' % (0.5 * simpson), 'int_{1/2}^{3/2} (for the disagreeing reading) = %.6f' % (1.5 / math.sqrt(1 + 2.25) - 0.5 / math.sqrt(1.25)))
c0 = Delta * ln(5) / 100
out('B-19', 'c0 = Delta ln 5 / 100 = %.6e' % c0)
out('B-20', '100/(Delta ln 5) = %.2f, squared (log m for c0 A >= 1) = %.6e' % (1 / c0, (1 / c0) ** 2))

# B-30 to B-38: Chebyshev's Vandermonde at M = 12
M = 12
out('B-30', 'binom(13,2) = %d' % math.comb(M + 1, 2))
lnn = sum((M + 1 - k) * ln(k) for k in range(2, M + 1))
out('B-31/B-32/B-33', 'ln n = %.6f' % lnn, 'ln n / 78 = %.6f' % (lnn / 78), 'ln 12 = %.6f' % ln(12))
def vp_fact(j, p):
    s, pk = 0, p
    while pk <= j:
        s += j // pk; pk *= p
    return s
primes12 = (2, 3, 5, 7, 11)
out('B-34', ', '.join('v_%d(n) = %d' % (p, sum(vp_fact(j, p) for j in range(1, M + 1))) for p in primes12))
fl = {p: sum(j // p for j in range(1, M + 1)) for p in primes12}
out('B-35', ', '.join('sum floor(j/%d) = %d' % (p, fl[p]) for p in primes12))
b36 = sum(fl[p] * ln(p) for p in primes12) / 78
b37 = sum(ln(p) / p for p in primes12)
frac = {p: sum(Fraction(j % p, p) for j in range(1, M + 1)) for p in primes12}
b38 = sum(float(frac[p]) * ln(p) for p in primes12) / 78
out('B-36/B-37/B-38', 'B-36 = %.6f' % b36, 'B-37 = %.6f' % b37, 'B-37 - B-36 = %.6f' % (b37 - b36), 'fractional sums ' + ', '.join('%s' % float(frac[p]) for p in primes12), '(1/78) sum ln p * frac = %.6f' % b38)

# A-14, B-39 to B-43, figure fig:effective right panel: the W tensor on the unit equilateral triangle
def hb(p):
    return 0.0 if p in (0.0, 1.0) else -(p * ln(p) + (1 - p) * ln(1 - p))
h13 = hb(1 / 3)
out('B-39/B-40', 'h(1/3) = %.6f bits = %.6f nats' % (h13 / ln(2), h13), '2^h(1/3) = %.6f = 3*2^(-2/3) = %.6f' % (2 ** (h13 / ln(2)), 3 * 2 ** (-2 / 3)))
ts = np.linspace(0, 1, 200001)
f = np.array([0.5 * (hb(t) + 2 * hb((1 - t) / 2)) for t in ts[1:-1]])
j = int(np.argmax(f))
out('B-41/B-42', 'argmax over t of (1/2)(h(t) + 2h((1-t)/2)) = %.5f' % ts[1:-1][j], 'max = %.6f nats (= (3/2)h(1/3) = %.6f nats = %.6f bits)' % (f[j], 1.5 * h13, 1.5 * h13 / ln(2)), 'rank bound (3/2) ln 2 = %.6f' % (1.5 * ln(2)))
out('A-14/B-43', 'W(unit triangle) = 1.5, g_i = W - 1 = 0.5, <s,s,s> value (1/2)(3*2 log s) = 3 log s')

# B-44 to B-50
out('B-44', ', '.join('W = %.1f: %.6f' % (W, ln(2) + W * ln(3)) for W in (0.5, 1, 1.5, 2)))
out('B-45/B-46/B-47/B-48', 'ln 2 = %.6f' % ln(2), 'ln(4/3) = %.6f' % ln(4 / 3), 'ln 1.5 = %.6f' % ln(1.5), 'ln 4 = %.6f' % ln(4))
out('B-49', ', '.join('k = %d: ln binom = %.6f, k(1 + ln(1000/k)) = %.6f' % (k, ln(math.comb(1000, k)), k * (1 + ln(1000 / k))) for k in (1, 10, 50, 100)))
out('B-50', ', '.join('R = %d: %.6e' % (R, math.exp(1 - R)) for R in (2, 5, 10)))

# B-51 to B-55: one scale at a time
for tag, X10, delta in (('B-51', 20, 0.1), ('B-52', 40, 0.1), ('B-53', 80, 0.1), ('B-54', 80, 0.4)):
    a = 0.5 - delta; xi = delta / 1000
    lm = a * X10 * LN10
    A = math.floor(math.sqrt(lm))
    out(tag, 'X = 1e%d, delta %.1f: log10 m = %.4g, m^xi = %.6f, m^2/X = 1e%.4g, A = %d, A ln 5 = %.5f' % (X10, delta, lm / LN10, math.exp(xi * lm), 2 * a * X10 - X10, A, A * ln(5)))
out('B-55', '12.8755/1.007396 = %.4f' % ((8 * ln(5)) / math.exp(1e-4 * 0.4 * 80 * LN10)))

# B-60 to B-67, B-69 to B-73: the Gaussian window
g1 = 14.134725141734693
out('B-60/B-61', '(2beta-1)/gamma^2: beta 0.75: %.6f, beta 0.6: %.6f (gamma 14.13)' % (0.5 / 14.13 ** 2, 0.2 / 14.13 ** 2))
for kap in (0.001, 0.0025):
    sig = math.sqrt(kap * 80 * LN10)
    out('B-62/B-63/B-64 kappa %.4f' % kap, 'sqrt(kappa) = %.4f' % math.sqrt(kap), 'sigma = sqrt(kappa ln 1e80) = %.4f' % sig, 'e^sigma = %.4f' % math.exp(sig))
out('B-65', '(21.02^2 - 14.13^2)*0.002/2 = %.4f' % ((21.02 ** 2 - 14.13 ** 2) * 0.002 / 2))
out('B-66/B-67', '2pi/14.13 = %.5f, periods per unit length = %.4f, fraction with cos >= 1/2 = %.6f' % (2 * math.pi / 14.13, 14.13 / (2 * math.pi), (2 * math.acos(0.5)) / (2 * math.pi)))
out('B-69', ', '.join('sigma %.1f: %.6f' % (s, s * math.sqrt(2 * math.pi)) for s in (0.5, 1.0)))
out('B-70', '2 sigma sqrt(2pi) X^-1/2 e^((1/4 - g1^2) sigma^2/2) at sigma 0.5, X 1e3 = %.4e' % (2 * 0.5 * math.sqrt(2 * math.pi) * 1e3 ** -0.5 * math.exp((0.25 - g1 ** 2) * 0.25 / 2)))
out('B-71', 'sigma sqrt(2pi) X^-3/2 e^(9 sigma^2/8) at X 1e3, sigma 1 = %.4e' % (math.sqrt(2 * math.pi) * 1e3 ** -1.5 * math.exp(9 / 8)))
out('B-72', 'e^(-g1^2 sigma^2/2) at sigma 0.5 = %.4e' % math.exp(-g1 ** 2 * 0.25 / 2))
out('B-73', '2 exp(-2 N t^2), N 1e4, t 0.02 = %.6e' % (2 * math.exp(-2 * 1e4 * 0.02 ** 2)))

# B-68: Proposition prop:window against the primes, sum_{n <= nmax} Lambda(n)/n exp(-(ln n - ln X)^2 / (2 sigma^2)) against sigma sqrt(2 pi)
nmax = args.nmax
sieve = np.ones(nmax + 1, dtype=bool); sieve[:2] = False
for p in range(2, int(nmax ** 0.5) + 1):
    if sieve[p]:
        sieve[p * p::p] = False
pr = np.nonzero(sieve)[0]
ns, lam = [pr.astype(np.float64)], [np.log(pr.astype(np.float64))]
pk = pr.astype(np.int64) ** 2
base = pr.astype(np.int64)
while True:
    keep = pk <= nmax
    if not keep.any():
        break
    ns.append(pk[keep].astype(np.float64)); lam.append(np.log(base[keep].astype(np.float64)))
    pk, base = pk[keep] * base[keep], base[keep]
ns = np.concatenate(ns); lam = np.concatenate(lam)
for X, sig in ((1e3, 0.5), (1e3, 1.0), (1e4, 0.5), (1e4, 1.0), (1e5, 0.5)):
    s = float(np.sum(lam / ns * np.exp(-(np.log(ns) - ln(X)) ** 2 / (2 * sig ** 2))))
    tail_u = ln(nmax) - ln(X)
    out('B-68 X %.0e sigma %.1f' % (X, sig), 'sum = %.8f' % s, 'sigma sqrt(2pi) = %.8f' % (sig * math.sqrt(2 * math.pi)), 'difference = %.3e' % (s - sig * math.sqrt(2 * math.pi)), 'cut at u = %.2f sigma' % (tail_u / sig))
print('done; primes up to %d: %d' % (nmax, len(pr)))

# Q-7: the threshold with A = ln(log m) (and its floor) against A = sqrt(log m), q = 1009, delta 1e-3
for div in (1000.0, 15.0):
    xs = h1_threshold(1e-3, 1009, xi=1e-3 / div)[2]
    xl = h1_threshold(1e-3, 1009, xi=1e-3 / div, A='log')[2]
    xlf = h1_threshold(1e-3, 1009, xi=1e-3 / div, A='log', floor=True)[2]
    out('Q-7 (xi delta/%d, q 1009)' % div, 'log10 X0: A = sqrt L %.6e, A = ln L %.6e, A = floor(ln L) %.6e' % (xs, xl, xlf), 'ratios %.4f, %.4f' % (xs / xl, xs / xlf))
