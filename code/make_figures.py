"""Draws Figures 1 and 2 from output/fig1_data.txt and output/fig2_data.txt.
Usage: python3 make_figures.py DATA_DIR FIGURE_DIR"""
import os
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
INK, SOFT, GRID = '#191919', '#666666', '#e3e3e3'; COL = ('#257de0', '#f47230', '#00b894'); STY = ('-', (0, (5, 2)), (0, (1.5, 1.5)))
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm', 'axes.formatter.use_mathtext': True, 'font.size': 10, 'axes.edgecolor': SOFT, 'axes.linewidth': .6, 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': SOFT, 'ytick.color': SOFT, 'xtick.labelcolor': INK, 'ytick.labelcolor': INK, 'axes.unicode_minus': False, 'pdf.fonttype': 42})
def axes(ax, xl, yl):
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.grid(axis='y', color=GRID, lw=.6); ax.set_axisbelow(True); ax.set_xlabel(xl); ax.set_ylabel(yl); ax.tick_params(width=.6, length=3)
data, out = sys.argv[1:3]
D = np.loadtxt(os.path.join(data, 'fig1_data.txt')); w = np.exp(D[:, 0]); fig, ax = plt.subplots(1, 2, figsize=(6.3, 2.7))
ax[0].plot(w, D[:, 1], color=COL[0], lw=1.6); axes(ax[0], 'wage (log scale)', 'marginal tax rate, percent'); ax[0].set_ylim(0, 45); ax[0].set_title('(a) optimal schedule', fontsize=10)
ax[1].axhline(0, color=SOFT, lw=.8)
for i, (c, lab, x, dy) in enumerate(((3, 'productivity +10%', 13, .25), (4, 'productivity +30%', 5.2, -.55))):
    ax[1].plot(w, D[:, c], color=COL[i], ls=STY[i], lw=1.6, label=lab)
ax[1].set_ylim(-3.6, .8); ax[1].legend(frameon=False, fontsize=8.5, loc='lower left', handlelength=2.6); axes(ax[1], 'wage (log scale)', 'change, percentage points'); ax[1].set_title('(b) effect of growth', fontsize=10)
for a in ax: a.set_xscale('log'); a.set_xticks([1, 2, 4, 8, 16, 32]); a.set_xticklabels(['1', '2', '4', '8', '16', '32']); a.minorticks_off(); a.set_xlim(1, np.exp(3.5))
fig.tight_layout(w_pad=2); fig.savefig(os.path.join(out, 'fig1_example.pdf'), metadata={'CreationDate': None}); plt.close(fig)
D = np.loadtxt(os.path.join(data, 'fig2_data.txt')); x = 100 * D[:, 0]; fig, ax = plt.subplots(figsize=(4.9, 2.9)); ax.axhline(0, color=SOFT, lw=.8)
for i, (lab, px, py) in enumerate(((r"$T'+e>0$: logarithmic utility", 38, 1.33), (r"$T'+e=0$", 6, .09), (r"$T'+e<0$: quadratic utility", 38, -.72))):
    ax.plot(x[:-1], D[:-1, 2 * i + 2], color=COL[i], ls=STY[i], lw=1.8); ax.text(px, py, lab, fontsize=9)
axes(ax, 'percentile of the wage distribution', 'change, percentage points'); ax.set_xlim(0, 100); ax.set_ylim(-.95, 1.85); fig.tight_layout(); fig.savefig(os.path.join(out, 'fig2_needs.pdf'), metadata={'CreationDate': None})
