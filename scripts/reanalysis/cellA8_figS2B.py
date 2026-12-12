# ============================================================
# CELL A8 — Fig. S2B dot plot, pDC panel GZMB -> CLEC4C
#   입력: adata_full.h5ad (obs.lineage 포함) 또는 메모리의 adata
#   출력: /kaggle/working/out_revision/A8/
#         FigS2B_dotplot.tif / .png            (600 dpi, 7.0 x 15.4 cm)
#         FigS2B_dotplot_source.csv            (증빙: 유전자x계통 평균발현·정규화·검출률)
#         FigS2B_pdc_panel_check.csv           (증빙: pDC 패널 마커 검출률)
#         out_revision_A8.zip
# ============================================================
import os, glob, zipfile, warnings
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scipy.sparse as sp

warnings.filterwarnings('ignore')
OUT = '/kaggle/working/out_revision/A8'
os.makedirs(OUT, exist_ok=True)

# ---------- 1. adata 확보 ----------
if 'adata' in globals():
    A = globals()['adata']
    print('[입력] 메모리의 adata 사용:', A.shape)
else:
    import anndata as ad
    cand = []
    for root in ['/kaggle/working', '/kaggle/input']:
        cand += glob.glob(root + '/**/*.h5ad', recursive=True)
    assert cand, 'h5ad를 찾지 못했습니다. 셀1·셀2를 먼저 실행하세요.'
    path = max(cand, key=os.path.getsize)
    print('[입력] h5ad 로드:', path)
    A = ad.read_h5ad(path)
    print('       ', A.shape)

# ---------- 2. lineage 라벨 ----------
if 'lineage' in A.obs.columns:
    lin = A.obs['lineage'].astype(str)
    print('[계통] adata.obs.lineage 사용')
else:
    lf = glob.glob('/kaggle/input/**/*Fig2A_lineage*.csv', recursive=True)
    assert lf, 'obs.lineage도 Fig2A_lineage.csv도 없습니다.'
    t = pd.read_csv(lf[0])
    bc = [c for c in t.columns if t[c].astype(str).str.contains('-1|[ACGT]{8}').mean() > 0.8][0]
    lc = [c for c in t.columns if c != bc and t[c].nunique() <= 15][0]
    m = dict(zip(t[bc].astype(str), t[lc].astype(str)))
    lin = pd.Series([m.get(b, 'NA') for b in A.obs_names.astype(str)], index=A.obs_names)
    print('[계통] %s 에서 복원 (미매칭 %d)' % (os.path.basename(lf[0]), (lin == 'NA').sum()))

# ---------- 3. 패널 (pDC: GZMB -> CLEC4C) ----------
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
OBS_KEY = {'Tumor': 'Tumor', 'Fibroblast': 'Fibroblast', 'Pericyte': 'Pericyte',
           'Skeletal muscle': 'Skeletal_muscle', 'Endothelial': 'Endothelial',
           'Macrophage': 'Macrophage', 'T cell': 'T_cell', 'B cell': 'B_cell',
           'Plasma cell': 'Plasma', 'pDC': 'pDC'}
GENES = [g for _, gs in PANELS for g in gs]
LINS = [p for p, _ in PANELS]
assert len(GENES) == len(set(GENES)), '패널 간 중복 유전자'

# ---------- 4. 발현 행렬 ----------
src = A.raw if A.raw is not None else A
names = pd.Index(np.asarray(src.var_names, dtype=str))
miss = [g for g in GENES if g not in names]
assert not miss, '유전자 미발견: %s' % miss
X = src[:, GENES].X
X = X.toarray() if sp.issparse(X) else np.asarray(X)
E = pd.DataFrame(X, index=A.obs_names.astype(str), columns=GENES)

mean = pd.DataFrame(index=GENES, columns=LINS, dtype=float)
pct = pd.DataFrame(index=GENES, columns=LINS, dtype=float)
ncell = {}
for L in LINS:
    sel = (lin.values == OBS_KEY[L])
    ncell[L] = int(sel.sum())
    assert ncell[L] > 0, '계통 %s 세포 0개 (obs 라벨명 확인)' % L
    sub = E.loc[sel]
    mean[L] = sub.mean(0)
    pct[L] = (sub > 0).mean(0) * 100
scaled = mean.div(mean.max(1).replace(0, np.nan), axis=0).fillna(0)
print('[세포수]', ncell)

# ---------- 5. 증빙 저장 ----------
long = (mean.stack().rename('mean_expression').to_frame()
        .join(scaled.stack().rename('scaled_mean'))
        .join(pct.stack().rename('pct_detected')))
long.index.names = ['gene', 'population']
long = long.reset_index()
long['n_cells'] = long['population'].map(ncell)
long.to_csv(OUT + '/FigS2B_dotplot_source.csv', index=False)

chk = pct.loc[[g for g in ['LILRA4', 'IRF7', 'CLEC4C'] if g in pct.index]].T
chk.insert(0, 'n_cells', [ncell[L] for L in chk.index])
chk.to_csv(OUT + '/FigS2B_pdc_panel_check.csv')
print('\n[pDC 패널 검출률 %]\n', chk.round(1).to_string())
print('\n[자기패널 최고값 점검]')
for L, gs in PANELS:
    bad = [g for g in gs if scaled.loc[g].idxmax() != L]
    print('  %-16s %s' % (L, 'OK' if not bad else '최고값 다른 계통: ' + str(
        {g: scaled.loc[g].idxmax() for g in bad})))

# ---------- 6. 작도 (7.0 x 15.4 cm) ----------
W, H = 7.0 / 2.54, 15.4 / 2.54
L_IN, R_IN, T_IN, B_IN = 0.68, 0.07, 0.62, 0.95      # inch 여백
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
        ss.append(SMIN + (SMAX - SMIN) * pct.loc[g, L] / 100.0)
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
for j, L in enumerate(LINS):
    ax.text(j + 0.18, -0.95, L, rotation=45, ha='left', va='bottom',
            fontsize=FS, rotation_mode='anchor', clip_on=False)
cum = 0
for _, gs in PANELS[:-1]:
    cum += len(gs)
    ax.axhline(cum - 0.5, color='#999999', lw=0.4, ls=(0, (4, 3)), zorder=1)

# 컬러바 (하단 블록 위쪽)
cax = fig.add_axes([(L_IN + 0.10) / W, 0.60 / H, 1.05 / W, 0.075 / H])
grad = np.linspace(0, 1, 256).reshape(1, -1)
cax.imshow(grad, aspect='auto', cmap=CMAP)
cax.set_xticks([]); cax.set_yticks([])
for s in cax.spines.values():
    s.set_linewidth(0.4)
cax.text(0.5, 1.55, 'scaled mean expression', transform=cax.transAxes,
         ha='center', va='bottom', fontsize=FS_SMALL)
cax.text(0.0, -0.45, '0', transform=cax.transAxes, ha='center', va='top', fontsize=FS_SMALL)
cax.text(1.0, -0.45, '1', transform=cax.transAxes, ha='center', va='top', fontsize=FS_SMALL)

# 크기 범례 (하단 블록 아래쪽)
lax = fig.add_axes([(L_IN + 0.10) / W, 0.10 / H, 1.60 / W, 0.22 / H])
lax.axis('off')
for k, p in enumerate([25, 50, 100]):
    lax.scatter([0.10 + 0.33 * k], [0.42], s=SMIN + (SMAX - SMIN) * p / 100.0,
                c=['#9A9A9A'], linewidths=0.18, edgecolors='#777777',
                transform=lax.transAxes, clip_on=False)
    lax.text(0.10 + 0.33 * k + 0.085, 0.42, str(p), transform=lax.transAxes,
             ha='left', va='center', fontsize=FS_SMALL)
lax.text(0.0, 1.02, '% expressing', transform=lax.transAxes,
         ha='left', va='bottom', fontsize=FS_SMALL)

# ---------- 7. 감사 ----------
fig.canvas.draw()
rend = fig.canvas.get_renderer()
texts = ax.get_yticklabels() + list(cax.texts) + list(lax.texts)   # 45도 라벨은 아래에서 별도 판정
from matplotlib.transforms import Bbox
def shrink(b, f=0.26):            # 글자 위아래 여백(ascender/descender)만큼 줄여서 판정
    dy = (b.y1 - b.y0) * f / 2
    return Bbox([[b.x0, b.y0 + dy], [b.x1, b.y1 - dy]])
bb = [shrink(t.get_window_extent(rend)) for t in texts]
ov = sum(1 for i in range(len(bb)) for j in range(i + 1, len(bb)) if bb[i].overlaps(bb[j]))
yl = sorted([t.get_window_extent(rend) for t in ax.get_yticklabels()], key=lambda b: b.y0)
gap = min(yl[i + 1].y0 - yl[i].y1 for i in range(len(yl) - 1)) * 72 / fig.dpi
print('[감사] y라벨 bbox 간 최소 간격 %.2f pt, 실제 글자 간격은 약 %.2f pt (글자 %.1f pt)' % (gap, gap + 0.26 * FS * 1.2, FS))
axw_pt = ax.get_window_extent(rend).width * 72 / fig.dpi
perp = (axw_pt / nl) / np.sqrt(2)
print('[감사] 계통 라벨(45도) 수직 간격 %.2f pt %s' % (perp, 'OK' if perp >= FS * 1.15 else '좁음'))
Wp, Hp = fig.get_size_inches() * fig.dpi
out = sum(1 for b in bb if b.x0 < -0.5 or b.y0 < -0.5 or b.x1 > Wp + 0.5 or b.y1 > Hp + 0.5)
print('\n[감사] 텍스트 겹침 %d · 캔버스 이탈 %d' % (ov, out))

fig.savefig(OUT + '/FigS2B_dotplot.tif', dpi=600, format='tiff',
            pil_kwargs={'compression': 'tiff_lzw'}, facecolor='white')
fig.savefig(OUT + '/FigS2B_dotplot.png', dpi=600, facecolor='white')
plt.close(fig)

zp = '/kaggle/working/out_revision_A8.zip'
with zipfile.ZipFile(zp, 'w', zipfile.ZIP_DEFLATED) as z:
    for f in sorted(os.listdir(OUT)):
        z.write(os.path.join(OUT, f), f)
print('\n저장 완료:', zp, '(%.1f MB)' % (os.path.getsize(zp) / 1e6))
