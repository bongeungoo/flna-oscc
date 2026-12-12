# Fig. S2B 재작도 (로컬) — Kaggle A8 산출 source CSV 사용, 원 제출본 패널 B 기하에 맞춤
import numpy as np, pandas as pd, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox

SRC = 'A8/FigS2B_dotplot_source.csv'
OUT = 'A8/FigS2B_dotplot_fit'
PANELS = [
    ('Tumor',           ['EPCAM', 'KRT5', 'KRT14', 'KRT17', 'KRT6A', 'SFN']),
    ('Fibroblast',      ['COL1A1', 'COL1A2', 'DCN', 'LUM']),
    ('Pericyte',        ['RGS5', 'NOTCH3', 'ACTA2', 'MYL9', 'TAGLN', 'PDGFRB']),
    ('Skeletal muscle', ['CKM', 'ACTA1', 'TTN', 'MYH2', 'DES']),
    ('Endothelial',     ['PECAM1', 'VWF', 'CDH5', 'CLDN5']),
    ('Macrophage',      ['LYZ', 'CD68', 'CD14', 'AIF1', 'ITGAX']),
    ('T cell',          ['CD3D', 'CD3E', 'TRAC', 'IL7R']),
    ('B cell',          ['CD79A', 'MS4A1', 'IGHM']),
    ('Plasma cell',     ['MZB1', 'JCHAIN', 'DERL3']),
    ('pDC',             ['LILRA4', 'IRF7', 'CLEC4C']),
]
GENES = [g for _, gs in PANELS for g in gs]
LINS = [p for p, _ in PANELS]
d = pd.read_csv(SRC)
scaled = d.pivot(index='gene', columns='population', values='scaled_mean').reindex(index=GENES, columns=LINS)
pct = d.pivot(index='gene', columns='population', values='pct_detected').reindex(index=GENES, columns=LINS)

W_CM, H_CM = float(sys.argv[1]) if len(sys.argv) > 1 else 5.90, float(sys.argv[2]) if len(sys.argv) > 2 else 15.16
W, H = W_CM / 2.54, H_CM / 2.54
L_IN, R_IN, T_IN, B_IN = 0.68, 0.20, 0.62, 0.92
FS, FS_SMALL = 6.2, 5.8
SMIN, SMAX = 1.5, 26.0
CMAP = plt.get_cmap('Reds')

fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([L_IN / W, B_IN / H, (W - L_IN - R_IN) / W, (H - T_IN - B_IN) / H])
ng, nl = len(GENES), len(LINS)
xs, ys, ss, cs = [], [], [], []
for j, L in enumerate(LINS):
    for i, g in enumerate(GENES):
        xs.append(j); ys.append(i)
        ss.append(SMIN + (SMAX - SMIN) * float(pct.loc[g, L]) / 100.0)
        cs.append(CMAP(float(scaled.loc[g, L])))
ax.scatter(xs, ys, s=ss, c=cs, linewidths=0.18, edgecolors='#777777', zorder=3)
ax.set_xlim(-0.6, nl - 0.4); ax.set_ylim(ng - 0.5, -0.5)
ax.set_xticks(range(nl)); ax.set_yticks(range(ng))
ax.set_xticklabels([]); ax.set_yticklabels(GENES, fontsize=FS)
for t in ax.get_yticklabels():
    t.set_fontstyle('italic')
ax.tick_params(axis='both', length=1.6, width=0.4, pad=1.6)
ax.xaxis.set_ticks_position('top')
for s in ax.spines.values():
    s.set_visible(False)
LAB = []
for j, L in enumerate(LINS):
    LAB.append(ax.text(j + 0.18, -0.95, L, rotation=45, ha='left', va='bottom', fontsize=FS,
            rotation_mode='anchor', clip_on=False))
cum = 0
for _, gs in PANELS[:-1]:
    cum += len(gs)
    ax.axhline(cum - 0.5, color='#999999', lw=0.4, ls=(0, (4, 3)), zorder=1)

CB_W, LG_W = 0.80, 1.30
cax = fig.add_axes([(L_IN + 0.04) / W, 0.58 / H, CB_W / W, 0.070 / H])
cax.imshow(np.linspace(0, 1, 256).reshape(1, -1), aspect='auto', cmap=CMAP)
cax.set_xticks([]); cax.set_yticks([])
for s in cax.spines.values():
    s.set_linewidth(0.4)
cax.text(0.5, 1.60, 'scaled mean expression', transform=cax.transAxes, ha='center', va='bottom', fontsize=FS_SMALL)
cax.text(0.0, -0.50, '0', transform=cax.transAxes, ha='center', va='top', fontsize=FS_SMALL)
cax.text(1.0, -0.50, '1', transform=cax.transAxes, ha='center', va='top', fontsize=FS_SMALL)

lax = fig.add_axes([(L_IN + 0.04) / W, 0.09 / H, LG_W / W, 0.21 / H])
lax.axis('off')
for k, p in enumerate([25, 50, 100]):
    lax.scatter([0.08 + 0.33 * k], [0.40], s=SMIN + (SMAX - SMIN) * p / 100.0, c=['#9A9A9A'],
                linewidths=0.18, edgecolors='#777777', transform=lax.transAxes, clip_on=False)
    lax.text(0.08 + 0.33 * k + 0.095, 0.40, str(p), transform=lax.transAxes, ha='left', va='center', fontsize=FS_SMALL)
lax.text(0.0, 1.05, '% expressing', transform=lax.transAxes, ha='left', va='bottom', fontsize=FS_SMALL)

fig.canvas.draw()
rend = fig.canvas.get_renderer()
def shrink(b, f=0.26):
    dy = (b.y1 - b.y0) * f / 2
    return Bbox([[b.x0, b.y0 + dy], [b.x1, b.y1 - dy]])
texts = ax.get_yticklabels() + list(cax.texts) + list(lax.texts)
bb = [shrink(t.get_window_extent(rend)) for t in texts]
bbl = [t.get_window_extent(rend) for t in LAB]
ov = sum(1 for i in range(len(bb)) for j in range(i + 1, len(bb)) if bb[i].overlaps(bb[j]))
Wp, Hp = fig.get_size_inches() * fig.dpi
out = sum(1 for b in bb + bbl if b.x0 < -0.5 or b.y0 < -0.5 or b.x1 > Wp + 0.5 or b.y1 > Hp + 0.5)
axw_pt = ax.get_window_extent(rend).width * 72 / fig.dpi
print('캔버스 %.2f x %.2f cm | 겹침 %d · 이탈 %d · 45도 라벨 간격 %.2f pt (글자 %.1f)'
      % (W_CM, H_CM, ov, out, (axw_pt / nl) / np.sqrt(2), FS))
fig.savefig(OUT + '.png', dpi=600, facecolor='white')
fig.savefig(OUT + '.tif', dpi=600, format='tiff', pil_kwargs={'compression': 'tiff_lzw'}, facecolor='white')
plt.close(fig)

from PIL import Image
a = np.array(Image.open(OUT + '.png').convert('L')) < 245
c = np.where(a.any(0))[0]; r = np.where(a.any(1))[0]
print('ink %d x %d px (목표 1215 x 3454), aspect %.3f (목표 2.842)'
      % (c.max() - c.min(), r.max() - r.min(), (r.max() - r.min()) / (c.max() - c.min())))
