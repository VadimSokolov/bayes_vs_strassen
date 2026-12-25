# tz_figs.py: the figures of the paper "Bayesian versus Strassen and the Riemann Hypothesis" (N. G. Polson and V. Sokolov, 2026) and of the electronic chapter on Strassen's spectrum in Volume III of Computing the Riemann Hypothesis.
#  fig/v3/tz_scales.pdf (tz:fig:scales)  left: exponents of X against a, for a multiplicity m = X^a: the threshold m^(-1) (xi -> 0), the excess X^(beta - 1) of a zero of real part beta for beta = 0.6 and 0.55,
#                                         the error X^(-1/2) of a window sum when the zeros are on the line, and the budget m^2 <= X of the tensor argument; the window 1 - beta < a < 1/2 is shaded for beta = 0.6.
#                                         right: the direct sum rule soft_W(c) = W log sum_j exp(c_j / W) for c = (2.5, 2, 1) against W, with its limit max_j c_j as W -> 0 and the bound max_j c_j + W log 3.
# Closed forms and one fixed point iteration; nothing is read from disk. Run: python3 -I code/tz_figs.py [--figdir DIR] [--prefix P] (default fig/v3 and tz_; the paper uses --prefix fig_).
import argparse, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(); ap.add_argument('--figdir', default=os.path.join('fig', 'v3')); ap.add_argument('--prefix', default='tz_')
args = ap.parse_args()
plt.rcParams.update({'font.size': 9, 'axes.grid': True, 'grid.alpha': 0.25, 'axes.spines.top': False, 'axes.spines.right': False})
os.makedirs(args.figdir, exist_ok=True)

fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.6, 2.7))

# left: where the multiplicity can sit
a = np.linspace(0.0, 0.75, 301)
ax.axvspan(0.4, 0.5, color='0.88', lw=0)
ax.plot(a, -a, color='C0', lw=1.6, label=r'required excess $m^{-1}$')
ax.axhline(0.6 - 1, color='C3', lw=1.4, label=r'zero, $X^{\beta-1}$, $\beta=0.6$')
ax.axhline(0.55 - 1, color='C3', lw=1.2, ls='--', label=r'zero, $X^{\beta-1}$, $\beta=0.55$')
ax.axhline(-0.5, color='0.35', lw=1.0, ls=':', label=r'error $X^{-1/2}$ on the line')
ax.axvline(0.5, color='0.2', lw=1.0, ls='-.', label=r'budget $m^{2}\leq X$')
ax.text(0.45, -0.69, 'window\nfor ' + r'$\beta=0.6$', ha='center', va='center', fontsize=7.5)
ax.set_xlim(0, 0.75); ax.set_ylim(-0.8, 0.32)
ax.set_xlabel(r'$a$, where $m=X^a$'); ax.set_ylabel(r'exponent of $X$')
ax.legend(loc='upper right', fontsize=6.8, framealpha=0.9)

# right: the direct sum rule as a free energy
c = np.array([2.5, 2.0, 1.0])
W = np.linspace(1e-3, 3.0, 400)
soft = np.array([w * np.log(np.sum(np.exp((c - c.max()) / w))) + c.max() for w in W])
bx.plot(W, soft, color='C0', lw=1.6, label=r'$\mathrm{soft}_W(c)=W\log\sum_j e^{c_j/W}$')
bx.axhline(c.max(), color='C3', lw=1.2, ls='--', label=r'$\max_j c_j$, the limit $W\to0$')
bx.plot(W, c.max() + W * np.log(len(c)), color='0.3', lw=1.0, ls=':', label=r'$\max_j c_j+W\log 3$')
bx.set_xlim(0, 3.0); bx.set_ylim(2.3, 6.0)
bx.set_xlabel(r'$W$'); bx.set_ylabel(r'value for $c=(2.5,2,1)$')
bx.legend(loc='upper left', fontsize=6.8, framealpha=0.9)

fig.tight_layout(); fig.savefig(os.path.join(args.figdir, args.prefix + 'scales.pdf')); plt.close(fig)
print('wrote', os.path.join(args.figdir, args.prefix + 'scales.pdf'))

# fig/v3/tz_effective.pdf (paper "Bayesian versus Strassen", fig:effective; not used in the book)
#   left: the heuristic lower bound for log10 X0 from m^xi > A log q / d (d = 1, A = sqrt(log m)), m = X^(1/2 - delta), q = 1009 (the least prime above the
#         working hypothesis q >= 1000 of the preprint's Theorem 20.1), against delta in [1e-6, 1e-3], the range the preprint allows, for the preprint's margin
#         xi = delta/1000 and for xi = delta/15, the largest margin its budgets allow; L = log m solves xi L = log(sqrt(L) log q) by fixed point iteration.
#   right: the maximum entropy form sum_i g_i H(P_i) for the W tensor e2e1e1 + e1e2e1 + e1e1e2 at the vertices of the unit equilateral triangle (g_i = 1/2),
#          along P = (t, (1-t)/2, (1-t)/2); its maximum (3/2) h(1/3) at t = 1/3 and the rank bound (3/2) log 2.
def log_m_threshold(delta, q, div=1000.0):
    xi = delta / div
    L = 1.0 / xi
    for _ in range(200):
        L = np.log(np.sqrt(L) * np.log(q)) / xi
    return L

def h(p):
    p = np.clip(p, 1e-300, 1.0)
    q = np.clip(1.0 - p, 1e-300, 1.0)
    return -(p * np.log(p) + q * np.log(q))

fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.6, 2.7))
deltas = np.logspace(-6, -3, 61)
for div, ls, lab in ((1000.0, '-', r'$\xi=\delta/1000$'), (15.0, '--', r'$\xi=\delta/15$')):
    lx = np.array([log_m_threshold(d, 1009, div) / ((0.5 - d) * np.log(10.0)) for d in deltas])
    ax.loglog(deltas, lx, color='C0', ls=ls, lw=1.5, label=lab)
ax.set_xlabel(r'$\delta$'); ax.set_ylabel(r'lower bound for $\log_{10}X_0$, $q=1009$')
ax.legend(loc='upper right', fontsize=7, framealpha=0.9)

t = np.linspace(0.0, 1.0, 401)
f = 0.5 * (h(t) + 2.0 * h((1.0 - t) / 2.0))
bx.plot(t, f, color='C0', lw=1.6, label=r'$\sum_i g_iH(P_i)$, $P=(t,\frac{1-t}{2},\frac{1-t}{2})$')
bx.axhline(1.5 * np.log(2.0), color='0.3', lw=1.0, ls=':', label=r'rank bound $\frac{3}{2}\log 2$')
bx.plot([1.0 / 3.0], [1.5 * h(1.0 / 3.0)], 'o', color='C3', ms=4, label=r'maximum $\frac{3}{2}h(\frac{1}{3})$ at $t=\frac{1}{3}$')
bx.set_xlim(0, 1); bx.set_ylim(0, 1.2)
bx.set_xlabel(r'$t$'); bx.set_ylabel(r'value (nats)')
bx.legend(loc='lower center', fontsize=6.8, framealpha=0.9)

fig.tight_layout(); fig.savefig(os.path.join(args.figdir, args.prefix + 'effective.pdf')); plt.close(fig)
print('wrote', os.path.join(args.figdir, args.prefix + 'effective.pdf'))
