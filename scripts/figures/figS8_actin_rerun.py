"""Fig. S8 — beta-actin in the lysates of the three experiments, re-analysed on separate membranes.

(A) the three membranes, (B) lane intensities quantified by the method used for Fig. S7C.
The scans are the films photographed at 300 dpi; only a linear contrast adjustment is applied
to the whole film for display, as for the other blot panels.
"""
import sys as _s; _s.path.insert(0, 'figs')
from style import INK, GREY, MID, W_FULL
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image

LANES = ['WT', 'Vector', 'KO', 'WT', 'Vector', 'KO']
KD = [60, 45, 35]

# geometry read off the scan (pixel coordinates of each saved film crop)
films = {
    'actin_rerun1': dict(band=228, lanes=[433, 525, 620, 713, 807, 901], dots=[169, 227, 301], dotx=366),
    'actin_rerun2': dict(band=290, lanes=[405, 497, 595, 685, 781, 875], dots=[251, 316, 390], dotx=367),
    'actin_rerun3': dict(band=249, lanes=[429, 522, 617, 711, 804, 901], dots=[197, 259, 331], dotx=361),
}

# the boxes of Fig. S7C scaled by the ratio of lane pitch (67 px there, 94 px here)
S = 94 / 67.0
RH, CW = int(round(20 * S)), int(round(22 * S))
B0, B1 = int(round(30 * S)), int(round(55 * S))


def raw(k):
    return np.asarray(Image.open(f'blots/png/{k}.png').convert('L')).astype(float)


def shown(a, box):
    """one pair of black and white points per film, applied linearly to the whole film"""
    y0, y1, x0, x1 = box
    sub = a[y0:y1, x0:x1]
    lo, hi = np.percentile(sub, 0.3), np.percentile(sub, 75)
    return np.clip((a - lo) / (hi - lo), 0, 1) * 240


def quantify(k):
    inv = 255 - raw(k); p = films[k]; yb = p['band']
    out = []
    for x in p['lanes']:
        win = inv[yb - RH:yb + RH, x - CW:x + CW]
        top = inv[yb - B1:yb - B0, x - CW:x + CW].mean()
        bot = inv[yb + B0:yb + B1, x - CW:x + CW].mean()
        out.append(float((win - (top + bot) / 2).clip(0).sum()))
    return np.array(out)


vals = {k: quantify(k) for k in films}
rel = {k: v / v.mean() for k, v in vals.items()}
M = np.vstack([rel[k] for k in films])

pd.DataFrame({'membrane': sum([[k] * 6 for k in films], []),
              'lane': list(range(1, 7)) * 3,
              'label': ['HSC2 WT', 'HSC2 Vector', 'HSC2 KO', 'Ca9.22 WT', 'Ca9.22 Vector', 'Ca9.22 KO'] * 3,
              'background_corrected_signal': np.round(np.concatenate([vals[k] for k in films]), 1),
              'relative_to_mean_of_six_lanes': np.round(np.concatenate([rel[k] for k in films]), 4)}
             ).to_csv('calc/figS8_actin_rerun_densitometry.csv', index=False)

rH = M[:, 2] / M[:, 1]
rC = M[:, 5] / M[:, 4]

fig = plt.figure(figsize=(W_FULL, 3.45), dpi=600)
gs = fig.add_gridspec(2, 1, height_ratios=[0.92, 1.00], left=0.105, right=0.975,
                      top=0.845, bottom=0.120, hspace=0.62)

# ---------------- (A) the three membranes ----------------
gsA = gs[0].subgridspec(1, 3, wspace=0.24)
for i, (k, p) in enumerate(films.items()):
    ax = fig.add_subplot(gsA[0, i])
    x0, x1 = p['dotx'] - 52, p['lanes'][5] + 86
    y0, y1 = min(p['dots'][0], p['band']) - 52, max(p['dots'][-1], p['band']) + 52
    a = shown(raw(k), (y0, y1, x0, x1))
    ax.imshow(a[y0:y1, x0:x1], cmap='gray', vmin=0, vmax=255, aspect='equal', interpolation='none')
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_linewidth(0.4); s.set_color(GREY)
    H, Wd = y1 - y0, x1 - x0
    for x, l in zip(p['lanes'], LANES):
        ax.annotate(l, (x - x0, p['band'] - y0 - 22), xytext=(x - x0, -0.13 * H), rotation=90,
                    ha='center', va='bottom', fontsize=5, annotation_clip=False,
                    arrowprops=dict(arrowstyle='-', lw=0.3, color=MID, shrinkA=1, shrinkB=0))
    ax.plot([p['lanes'][0] - x0 - 26, p['lanes'][2] - x0 + 22], [-0.56 * H] * 2, color='black', lw=0.7, clip_on=False)
    ax.plot([p['lanes'][3] - x0 - 22, p['lanes'][5] - x0 + 26], [-0.56 * H] * 2, color='black', lw=0.7, clip_on=False)
    ax.text(p['lanes'][0] - x0 - 26, -0.60 * H, 'HSC2', ha='left', va='bottom', fontsize=5)
    ax.text(p['lanes'][5] - x0 + 26, -0.60 * H, 'Ca9.22', ha='right', va='bottom', fontsize=5)
    for y, l in zip(p['dots'], KD):
        ax.annotate(f'{l}', (p['dotx'] - x0 - 8, y - y0), xytext=(-0.10 * Wd, y - y0), ha='right', va='center',
                    fontsize=5, annotation_clip=False,
                    arrowprops=dict(arrowstyle='-', lw=0.3, color=MID, shrinkA=1, shrinkB=0))
    ax.text(-0.10 * Wd, p['dots'][0] - y0 - 0.115 * H, 'kDa', ha='right', va='center', fontsize=5)
    ax.text(0.5, -0.07, f'membrane {i + 1}', transform=ax.transAxes, ha='center', va='top',
            fontsize=5.6, color=MID)

# ---------------- (B) lane intensities ----------------
ax = fig.add_subplot(gs[1])
xs = [0, 1, 2, 3.4, 4.4, 5.4]
ax.bar(xs, M.mean(0), width=0.68, color='white', edgecolor='black', lw=0.9, zorder=2)
rng = np.random.default_rng(0)
for j, x in enumerate(xs):
    ax.scatter(x + rng.uniform(-0.14, 0.14, 3), M[:, j], s=5.5, facecolors='none',
               edgecolors=INK, linewidths=0.5, zorder=3, clip_on=False)
ax.set_xticks(xs); ax.set_xticklabels(LANES, fontsize=6)
ax.set_ylabel('β-actin signal\n(normalized to mean of six lanes)')
ax.set_ylim(0, 2.05)
for a_, b_, t in [(0, 2, 'HSC2'), (3.4, 5.4, 'Ca9.22')]:
    ax.plot([a_ - 0.4, b_ + 0.4], [1.90, 1.90], color='black', lw=0.7, clip_on=False)
    ax.text((a_ + b_) / 2, 1.93, t, ha='center', va='bottom', fontsize=6.5)
ax.text(0.5, -0.30, 'knockout-to-vector ratio: HSC2 %.2f ± %.2f, Ca9.22 %.2f ± %.2f (mean ± SD, three membranes)'
        % (rH.mean(), rH.std(ddof=1), rC.mean(), rC.std(ddof=1)),
        transform=ax.transAxes, ha='center', va='top', fontsize=5.6, color=MID)
ax.spines[['top', 'right']].set_visible(False)

fig.text(0.012, 0.950, 'A', fontsize=11, fontweight='bold', va='top')
fig.text(0.012, fig.axes[3].get_position().y1 + 0.075, 'B', fontsize=11, fontweight='bold', va='bottom')

fig.savefig('figs/Figure_S8_new.tif', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
fig.savefig('figs/Figure_S8_new.png', dpi=140)
print('S8 relative:', np.round(M, 3))
print('S8 mean:', np.round(M.mean(0), 3))
print('KO/Vector HSC2 %.3f ± %.3f   Ca9.22 %.3f ± %.3f' % (rH.mean(), rH.std(ddof=1), rC.mean(), rC.std(ddof=1)))
