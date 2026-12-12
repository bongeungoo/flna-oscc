import sys as _s; _s.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from style import INK, ACCENT, COOL, GREY, MID
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
from PIL import Image
from scipy.stats import ttest_1samp
for f in ['LiberationSans-Regular', 'LiberationSans-Bold', 'LiberationSans-Italic']:
    font_manager.fontManager.addfont(f'/usr/share/fonts/truetype/liberation/{f}.ttf')

LANES = ['WT', 'Vector', 'KO', 'WT', 'Vector', 'KO']
KD = [245, 180, 140, 100, 75]
films = {
 'film1': dict(band=365, lanes=[350, 407, 468, 549, 616, 680], dots=[395, 452, 527, 612, 702]),
 'film2': dict(band=350, lanes=[340, 393, 452, 530, 585, 642], dots=[400, 462, 524, 611, 705]),
 'film3': dict(band=352, lanes=[342, 400, 458, 548, 609, 668], dots=[385, 450, 522, 606, 700]),
}

def load(k):
    a = np.asarray(Image.open(f'blots/png/{k}.png').convert('L')).astype(float)
    lo, hi = np.percentile(a, [0.5, 99.5])
    return np.clip((a - lo) / (hi - lo), 0, 1) * 255

def film_box(a):
    """bounding box of the exposed film sheet (darker than the surrounding page)"""
    m = a < 225
    cols = m.mean(0) > 0.6; rows = m.mean(1) > 0.6
    x = np.where(cols)[0]; y = np.where(rows)[0]
    return x.min(), y.min(), x.max(), y.max()

fig = plt.figure(figsize=(5.85, 7.65), dpi=600)
gs = fig.add_gridspec(4, 2, height_ratios=[1.22, 0.85, 0.42, 0.80], width_ratios=[1.25, 1],
                      left=0.10, right=0.975, top=0.925, bottom=0.055, wspace=0.34, hspace=0.80)

# ---------------- (A) three uncropped FLNA films ----------------
gsA = gs[0, :].subgridspec(1, 3, wspace=0.26)
for i, (k, p) in enumerate(films.items()):
    ax = fig.add_subplot(gsA[0, i]); a = load(k)
    x0, y0, x1, y1 = film_box(a)
    inv_ = 255 - a[:, max(x0, p['lanes'][0] - 70):min(x1, p['lanes'][5] + 70)]
    rp = inv_.mean(1); thr_ = np.median(rp) + 3 * rp.std()
    rows_ = np.where(rp > thr_)[0]; rows_ = rows_[(rows_ > y0) & (rows_ < y1)]
    if len(rows_): y0 = max(y0, int(rows_.min()) - 75)
    ax.imshow(a[y0:y1, x0:x1], cmap='gray', vmin=0, vmax=255, aspect='equal', interpolation='none')
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_linewidth(0.4); s.set_color(GREY)
    for x, l in zip(p['lanes'], LANES):
        ax.annotate(l, (x - x0, p['band'] - y0 - 30), xytext=(x - x0, -0.07 * (y1 - y0)), rotation=90,
                    ha='center', va='bottom', fontsize=5, annotation_clip=False,
                    arrowprops=dict(arrowstyle='-', lw=0.3, color=MID, shrinkA=1, shrinkB=0))
    ax.plot([p['lanes'][0] - x0 - 18, p['lanes'][2] - x0 + 14], [-0.215 * (y1 - y0)] * 2, color='black', lw=0.7, clip_on=False)
    ax.plot([p['lanes'][3] - x0 - 14, p['lanes'][5] - x0 + 18], [-0.215 * (y1 - y0)] * 2, color='black', lw=0.7, clip_on=False)
    ax.text(p['lanes'][0] - x0 - 18, -0.228 * (y1 - y0), 'HSC2', ha='left', va='bottom', fontsize=5)
    ax.text(p['lanes'][5] - x0 + 18, -0.228 * (y1 - y0), 'Ca9.22', ha='right', va='bottom', fontsize=5)
    for y, l in zip(p['dots'], KD):
        ax.annotate(f'{l}', (-6, y - y0), xytext=(-0.085 * (x1 - x0), y - y0), ha='right', va='center', fontsize=5,
                    annotation_clip=False, arrowprops=dict(arrowstyle='-', lw=0.3, color=MID, shrinkA=1, shrinkB=0))
    ax.text(-0.085 * (x1 - x0), p['dots'][0] - y0 - 0.055 * (y1 - y0), 'kDa', ha='right', va='center', fontsize=5)
    lo_, hi_ = p['lanes'][0] - 40 - x0, p['lanes'][5] + 40 - x0
    ax.add_patch(Rectangle((lo_, p['band'] - 42 - y0), hi_ - lo_, 84, fill=False, ec='black', lw=0.6))
    ax.add_patch(Rectangle((lo_, p['dots'][3] - y0), hi_ - lo_, p['dots'][4] - p['dots'][3], fill=False, ec=ACCENT, lw=0.6, ls=(0, (2.5, 2))))
    ax.set_xlim(0, x1 - x0); ax.set_ylim(y1 - y0, 0)
    ax.text(0.5, -0.045, f'replicate {i + 1}', transform=ax.transAxes, ha='center', va='top', fontsize=6.5)

# ---------------- (B) intensity profile over the 75–245 kDa range ----------------
ax = fig.add_subplot(gs[1, 0])
p = films['film2']; a = load('film2'); inv = 255 - a
co = np.polyfit(p['dots'], np.log10(KD), 1)
ys = np.arange(p['band'] - 55, p['dots'][4] + 30)
kd_at = np.polyval(co, ys)
for x, l, c, ls in zip(p['lanes'], LANES, [INK] * 3 + ['#B3350B'] * 3, [':', '-', '--'] * 2):   # WT 점선, Vector 실선, KO 파선
    prof = inv[ys, x - 22:x + 22].mean(1)
    base = np.percentile(prof, 10)
    ax.plot(kd_at, prof - base, lw=0.7, color=c, ls=ls, label=f'{"HSC2" if x in p["lanes"][:3] else "Ca9.22"} {l}')
TK=[300,245,180,140,100,75]
ax.set_xticks(np.log10(TK)); ax.set_xticklabels(TK); ax.invert_xaxis()
ax.set_xlabel('Apparent molecular weight (kDa)'); ax.set_ylabel('Background-corrected\nintensity (a.u.)')
ax.axvspan(np.log10(100), np.log10(75), color=ACCENT, alpha=0.08, lw=0)
yl=ax.get_ylim(); ax.set_ylim(yl[0], yl[1]*1.70)
ax.text(0.995, 0.62, 'expected position of a\n~90 kDa fragment', transform=ax.transAxes, ha='right', va='top', fontsize=5, color=ACCENT)
ax.annotate('full-length\nfilamin A', (np.polyval(co,p['band']), ax.get_ylim()[1]*0.45), xytext=(np.log10(225), ax.get_ylim()[1]*0.47), fontsize=5, ha='left', va='center', arrowprops=dict(arrowstyle='-', lw=0.4, color=INK))
ax.legend(fontsize=4.8, frameon=False, ncol=2, loc='upper left', bbox_to_anchor=(0.27,1.00), handlelength=1.5, labelspacing=0.22, columnspacing=0.9)
ax.spines[['top', 'right']].set_visible(False)

# ---------------- (C) beta-actin lane intensities ----------------
ax = fig.add_subplot(gs[1, 1])
g = np.asarray(Image.open('blots/png/actin12.png').convert('L')).astype(float); invA = 255 - g
yb = int(np.argmax(invA.mean(1)))
lx = [136, 188, 250, 330, 393, 470]
vals = []
for x in lx:
    win = invA[yb - 20:yb + 20, x - 22:x + 22]; top = invA[yb - 55:yb - 30, x - 22:x + 22].mean(); bot = invA[yb + 30:yb + 55, x - 22:x + 22].mean()
    vals.append(float((win - (top + bot) / 2).clip(0).sum()))
v = np.array(vals) / np.mean(vals)
pd.DataFrame({'lane': range(1, 7), 'label': ['HSC2 WT', 'HSC2 Vector', 'HSC2 KO', 'Ca9.22 WT', 'Ca9.22 Vector', 'Ca9.22 KO'],
              'background_corrected_signal': np.round(vals, 1), 'relative_to_mean_of_six_lanes': np.round(v, 4)}
             ).to_csv('calc/figS7C_actin_densitometry.csv', index=False)
xs = [0, 1, 2, 3.4, 4.4, 5.4]
ax.bar(xs, v, width=0.68, color='white', edgecolor='black', lw=0.9)
ax.set_xticks(xs); ax.set_xticklabels(LANES, fontsize=6)
ax.set_ylabel('β-actin signal\n(normalized to mean of six lanes)')
ax.set_ylim(0, 1.95)
for a_, b_, t in [(0, 2, 'HSC2'), (3.4, 5.4, 'Ca9.22')]:
    ax.plot([a_ - 0.4, b_ + 0.4], [1.72, 1.72], color='black', lw=0.7, clip_on=False)
    ax.text((a_ + b_) / 2, 1.75, t, ha='center', va='bottom', fontsize=6.5)
ax.spines[['top', 'right']].set_visible(False)

# ---------------- (D) complete beta-actin membrane ----------------
gsD = gs[2, :].subgridspec(1, 3, width_ratios=[0.07, 0.50, 0.43], wspace=0)
ax = fig.add_subplot(gsD[0, 1]); ax.set_anchor('W')
lo, hi = np.percentile(g, [0.5, 99.5]); gA = np.clip((g - lo) / (hi - lo), 0, 1) * 255
ax.imshow(gA[yb - 72:yb + 88, :], cmap='gray', vmin=0, vmax=255, aspect='equal', interpolation='none')
ax.set_xticks([]); ax.set_yticks([])
for s in ax.spines.values(): s.set_linewidth(0.4); s.set_color(GREY)
for x, l in zip(lx, LANES): ax.text(x / gA.shape[1], 1.03, l, transform=ax.transAxes, rotation=90, ha='center', va='bottom', fontsize=5)
gb = lambda a_, b_: ((a_ - 25) / gA.shape[1], (b_ + 25) / gA.shape[1])
for a_, b_, t in [(lx[0], lx[2], 'HSC2'), (lx[3], lx[5], 'Ca9.22')]:
    xa, xb = gb(a_, b_)
    ax.plot([xa, xb], [1.72, 1.72], transform=ax.transAxes, color='black', lw=0.7, clip_on=False)
    ax.text((xa + xb) / 2, 1.75, t, transform=ax.transAxes, ha='center', va='bottom', fontsize=6)
ax.text(0.995, -0.06, 'lanes 7–12: unrelated experiment, not part of this study', transform=ax.transAxes, ha='right', va='top', fontsize=5, color=MID)
ax.text(-0.012, 0.5, 'β-actin', transform=ax.transAxes, ha='right', va='center', fontsize=6)
ax.add_patch(Rectangle((lx[0] - 32, 8), lx[5] - lx[0] + 64, 144, fill=False, ec='black', lw=0.6))
ax.set_xlim(0, gA.shape[1]); ax.set_ylim(160, 0)

# ---------------- (E) p-FAK / total FAK blot and ratio ----------------
gsE = gs[3, :].subgridspec(1, 2, width_ratios=[1.25, 1], wspace=0.34)
_bb = gsE[0, 0].get_position(fig)
ax = fig.add_axes([_bb.x0 + 0.06, _bb.y0, (_bb.x1 - _bb.x0) * 0.72, _bb.y1 - _bb.y0]); ax.set_anchor('W')
f = np.asarray(Image.open('blots/png/fak_rep1.png').convert('L')).astype(float)
lo, hi = np.percentile(f, [0.5, 99.5]); fA = np.clip((f - lo) / (hi - lo), 0, 1) * 255
base = [155, 250, 340, 430, 525, 615, 705]; cx = [(base[i] + base[i + 1]) // 2 for i in range(6)]
s1 = fA[236 - 45:236 + 45, 120:760]; s2 = fA[625 - 45:625 + 45, 120:760]
gap = np.full((14, s1.shape[1]), 255.0)
comp = np.vstack([s1, gap, s2])
ax.imshow(comp, cmap='gray', vmin=0, vmax=255, aspect='equal', interpolation='none')
ax.set_xticks([]); ax.set_yticks([])
for s in ax.spines.values(): s.set_visible(False)
for x, l in zip(cx, LANES): ax.text((x - 120) / comp.shape[1], 1.03, l, transform=ax.transAxes, rotation=90, ha='center', va='bottom', fontsize=5)
gb = lambda a_, b_: ((a_ - 120 - 25) / comp.shape[1], (b_ - 120 + 25) / comp.shape[1])
for a_, b_, t in [(cx[0], cx[2], 'HSC2'), (cx[3], cx[5], 'Ca9.22')]:
    xa, xb = gb(a_, b_)
    ax.plot([xa, xb], [1.58, 1.58], transform=ax.transAxes, color='black', lw=0.7, clip_on=False)
    ax.text((xa + xb) / 2, 1.62, t, transform=ax.transAxes, ha='center', va='bottom', fontsize=6)
ax.text(-0.012, 0.76, 'p-FAK\n(Tyr397)', transform=ax.transAxes, ha='right', va='center', fontsize=6)
ax.text(-0.012, 0.24, 'total FAK', transform=ax.transAxes, ha='right', va='center', fontsize=6)
ax.set_xlim(0, comp.shape[1]); ax.set_ylim(comp.shape[0], 0)

ax = fig.add_subplot(gsE[0, 1])
d = pd.read_csv('calc/fak_densitometry_rev.csv')
d['pFAK_FAK_raw'] = d.pFAK / d.FAK   # ratio from raw intensities (the pFAK_FAK column is rounded)
ca = d[d.lane.isin([5, 6])].pivot(index='rep', columns='label', values='pFAK_FAK_raw')
vv, kk = ca['Ca9.22 Vector'].values, ca['Ca9.22 KO'].values; ratio = kk / vv
for pos, arr in [(0, vv), (1, kk)]:
    ax.bar(pos, arr.mean(), width=0.6, color='white', edgecolor='black', lw=0.9, zorder=2)
    ax.errorbar(pos, arr.mean(), yerr=arr.std(ddof=1), color='black', capsize=3, capthick=0.8, lw=0.8, zorder=3)
    ax.scatter([pos - 0.14, pos, pos + 0.14], arr, s=11, color='black', zorder=4)
Pv = ttest_1samp(np.log(ratio), 0).pvalue
ax.plot([0, 0, 1, 1], [0.63, 0.66, 0.66, 0.63], color='black', lw=0.8)
ax.text(0.5, 0.67, f'$P$ = {Pv:.3f}', ha='center', va='bottom', fontsize=6.5)
ax.set_xticks([0, 1]); ax.set_xticklabels(['Vector', 'KO'], fontsize=6.5); ax.set_xlim(-0.6, 1.6)
ax.set_ylim(0, 0.82); ax.set_ylabel('p-FAK (Tyr397) / total FAK'); ax.spines[['top', 'right']].set_visible(False)
ax.set_title(f'Ca9.22; KO/Vector = {ratio.mean():.2f} ± {ratio.std(ddof=1):.2f}\np-FAK below detection in HSC2', fontsize=5.8, loc='left', pad=5)

# panel letters
letters = [(fig.axes[0], 'A', 0.012, 0.030), (fig.axes[3], 'B', 0.012, 0.018), (fig.axes[4], 'C', 0.505, 0.018),
           (fig.axes[5], 'D', 0.012, 0.030), (fig.axes[6], 'E', 0.012, 0.045), (fig.axes[7], 'F', 0.505, 0.045)]
yEF = max(fig.axes[6].get_position().y1, fig.axes[7].get_position().y1) + 0.045
for ax_, l, xx, dy in letters:
    bb = ax_.get_position(); yy = yEF if l in 'EF' else bb.y1 + dy
    fig.text(xx, yy, l, fontsize=11, fontweight='bold', va='bottom')
fig.savefig('figs/Figure_S7.tif', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
fig.savefig('figs/Figure_S7.png', dpi=140)
print('beta-actin normalized:', np.round(v, 3), 'p-FAK ratio', np.round(ratio, 3), 'P', round(Pv, 3))
