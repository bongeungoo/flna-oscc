# ============================================================
# CELL A8 — GEO 재복원 + Fig. S2B 도트플롯 재출력 (pDC 패널 GZMB -> CLEC4C)
#   선행: Fig2A_lineage.csv 를 Upload 또는 Add Input 으로 올려둘 것
#   anndata·scanpy 불필요 (scipy.io 로 직접 읽음), 소요 10-15분
#   출력: /kaggle/working/out_revision/A8/  + out_revision_A8.zip
# ============================================================
import os, re, glob, time, zipfile, tarfile, urllib.request
import numpy as np, pandas as pd, scipy.io as sio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox

OUT = '/kaggle/working/out_revision/A8'
WORK = '/kaggle/working/_geo'
os.makedirs(OUT, exist_ok=True); os.makedirs(WORK, exist_ok=True)

# ---------- 1. 계통 라벨 ----------
lf = sorted(glob.glob('/kaggle/input/**/*lineage*.csv', recursive=True) +
            glob.glob('/kaggle/working/**/*lineage*.csv', recursive=True))
assert lf, 'Fig2A_lineage.csv 를 Upload 또는 Add Input 으로 올린 뒤 실행하세요.'
lin = pd.read_csv(lf[0], index_col=0)
lin['bc'] = [str(i).rsplit('-', 1)[0] for i in lin.index]
lin['key'] = lin['sample'].astype(str) + '|' + lin['bc']
LMAP = pd.Series(lin['lineage'].astype(str).values, index=lin['key'].values)
print('[계통] %s — %d 세포, %d 검체' % (os.path.basename(lf[0]), len(lin), lin['sample'].nunique()))

# ---------- 2. GEO 원자료 ----------
TAR = WORK + '/GSE164690_RAW.tar'
URL = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164690/suppl/GSE164690_RAW.tar'
if not (os.path.exists(TAR) and os.path.getsize(TAR) > 7e8):
    print('[다운로드]', URL)
    t0 = time.time(); urllib.request.urlretrieve(URL, TAR)
    print('   %.2f GB · %.0f초' % (os.path.getsize(TAR) / 1e9, time.time() - t0))
else:
    print('[다운로드] 생략 (이미 있음 %.2f GB)' % (os.path.getsize(TAR) / 1e9))

tf = tarfile.open(TAR)
groups = {}
for m in tf.getmembers():
    if not m.isfile():
        continue
    b = os.path.basename(m.name)
    for suf, kind in [('barcodes.tsv.gz', 'bc'), ('features.tsv.gz', 'ft'),
                      ('genes.tsv.gz', 'ft'), ('matrix.mtx.gz', 'mx')]:
        if b.endswith(suf):
            groups.setdefault(b[:-len(suf)].rstrip('_.'), {})[kind] = m
samples = {k: v for k, v in groups.items()
           if len(v) == 3 and 'cd45n' in k.lower() and 'cd45p' not in k.lower()}
print('[tar] 멤버 %d · 3파일 그룹 %d · CD45n %d' % (len(tf.getmembers()), len(groups), len(samples)))
assert len(samples) == 15, '검체 15개가 아님: %s' % sorted(samples)

# ---------- 3. 패널 ----------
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
EXTRA = ['GZMB', 'TCF4', 'FLNA']                 # 재현 확인용 (그림에는 넣지 않음)
ALL = GENES + EXTRA
assert len(ALL) == len(set(ALL))

# ---------- 4. 검체별로 읽어 누적 ----------
sums = pd.DataFrame(0.0, index=ALL, columns=sorted(set(OBS_KEY.values())))
dets = pd.DataFrame(0, index=ALL, columns=sums.columns)
ncell = pd.Series(0, index=sums.columns, dtype=int)
kept_total = 0
for si, (pref, mem) in enumerate(sorted(samples.items()), 1):
    hn = re.search(r'(HN\d+)', pref)
    assert hn, '검체명 추출 실패: %s' % pref
    hn = hn.group(1)
    paths = {}
    for kind, m in mem.items():
        try:
            tf.extract(m, WORK, filter='data')
        except TypeError:
            tf.extract(m, WORK)
        paths[kind] = os.path.join(WORK, m.name)
    bcs = pd.read_csv(paths['bc'], header=None)[0].astype(str).values
    ft = pd.read_csv(paths['ft'], header=None, sep='\t')
    sym = ft[1].astype(str).values if ft.shape[1] > 1 else ft[0].astype(str).values
    X = sio.mmread(paths['mx']).tocsr()                      # genes x cells
    assert X.shape == (len(sym), len(bcs)), 'shape 불일치 %s %s' % (X.shape, (len(sym), len(bcs)))

    tot = np.asarray(X.sum(0)).ravel().astype(float)          # 전체 유전자 기준 총 counts
    keys = np.array([hn + '|' + b for b in bcs])
    keep = np.isin(keys, LMAP.index.values)
    lab = LMAP.reindex(keys[keep]).values
    kept_total += int(keep.sum())

    first = {}
    for i, s in enumerate(sym):
        if s not in first:
            first[s] = i
    gi = [first[g] for g in ALL if g in first]
    gn = [g for g in ALL if g in first]
    sub = np.asarray(X[gi][:, keep].todense(), dtype=float)   # genes x kept cells
    t = tot[keep]; t[t == 0] = 1.0
    nrm = np.log1p(sub / t * 1e4)
    for L in sums.columns:
        m = (lab == L)
        if m.sum() == 0:
            continue
        sums.loc[gn, L] += nrm[:, m].sum(1)
        dets.loc[gn, L] += (sub[:, m] > 0).sum(1)
        ncell[L] += int(m.sum())
    for p in paths.values():
        os.remove(p)
    print('  [%2d/15] %s  cells %5d -> kept %5d' % (si, hn, len(bcs), int(keep.sum())))
tf.close()

# ---------- 5. 체크포인트 ----------
exp = {'Tumor': 13897, 'Endothelial': 8385, 'T_cell': 7123, 'Fibroblast': 4158, 'Macrophage': 2202,
       'B_cell': 1307, 'Plasma': 868, 'Pericyte': 774, 'pDC': 225, 'Skeletal_muscle': 128}
print('\n[체크포인트] 복원 세포 %d (기대 39067) %s' % (kept_total, 'OK' if kept_total == 39067 else '불일치'))
for k, v in exp.items():
    print('  %-16s %6d (기대 %6d) %s' % (k, ncell[k], v, 'OK' if ncell[k] == v else '불일치'))

mean = sums.div(ncell, axis=1)
pct = dets.div(ncell, axis=1) * 100
a5 = {'LILRA4': 45.3, 'CLEC4C': 26.7, 'TCF4': 51.1, 'IRF7': 55.6, 'GZMB': 60.4}
print('\n[pDC 검출률 재현 확인]')
for g, v in a5.items():
    got = float(pct.loc[g, 'pDC'])
    print('  %-7s %5.1f%% (A5 %5.1f%%) %s' % (g, got, v, 'OK' if abs(got - v) <= 0.6 else '차이'))

# ---------- 6. 증빙 저장 ----------
mean_p, pct_p = mean.loc[GENES], pct.loc[GENES]
scaled = mean_p.div(mean_p.max(1).replace(0, np.nan), axis=0).fillna(0)
mean_p.columns = pct_p.columns = scaled.columns = sums.columns
inv = {v: k for k, v in OBS_KEY.items()}
long = (mean_p.stack().rename('mean_expression').to_frame()
        .join(scaled.stack().rename('scaled_mean')).join(pct_p.stack().rename('pct_detected')))
long.index.names = ['gene', 'population']
long = long.reset_index()
long['population'] = long['population'].map(inv)
long['n_cells'] = long['population'].map({k: int(ncell[v]) for k, v in OBS_KEY.items()})
long.to_csv(OUT + '/FigS2B_dotplot_source.csv', index=False)
chk = pct.loc[['LILRA4', 'IRF7', 'CLEC4C', 'TCF4', 'GZMB']].T
chk.insert(0, 'n_cells', [int(ncell[c]) for c in chk.index])
chk.to_csv(OUT + '/FigS2B_pdc_panel_check.csv')
print('\n[pDC 패널 검출률 %]\n', chk.round(1).to_string())
print('\n[자기패널 최고값 점검]')
for L, gs in PANELS:
    bad = [g for g in gs if inv[scaled.loc[g].idxmax()] != L]
    print('  %-16s %s' % (L, 'OK' if not bad else '최고값 다름: ' + str({g: inv[scaled.loc[g].idxmax()] for g in bad})))

# ---------- 7. 작도 (7.0 x 15.4 cm) ----------
LINS = [p for p, _ in PANELS]
W, H = 7.0 / 2.54, 15.4 / 2.54
L_IN, R_IN, T_IN, B_IN = 0.68, 0.07, 0.62, 0.95
FS, FS_SMALL = 6.2, 5.8
SMIN, SMAX = 1.5, 26.0
CMAP = plt.get_cmap('Reds')

fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([L_IN / W, B_IN / H, (W - L_IN - R_IN) / W, (H - T_IN - B_IN) / H])
ng, nl = len(GENES), len(LINS)
xs, ys, ss, cs = [], [], [], []
for j, L in enumerate(LINS):
    col = OBS_KEY[L]
    for i, g in enumerate(GENES):
        xs.append(j); ys.append(i)
        ss.append(SMIN + (SMAX - SMIN) * float(pct_p.loc[g, col]) / 100.0)
        cs.append(CMAP(float(scaled.loc[g, col])))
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

cax = fig.add_axes([(L_IN + 0.10) / W, 0.60 / H, 1.05 / W, 0.075 / H])
cax.imshow(np.linspace(0, 1, 256).reshape(1, -1), aspect='auto', cmap=CMAP)
cax.set_xticks([]); cax.set_yticks([])
for s in cax.spines.values():
    s.set_linewidth(0.4)
cax.text(0.5, 1.55, 'scaled mean expression', transform=cax.transAxes, ha='center', va='bottom', fontsize=FS_SMALL)
cax.text(0.0, -0.45, '0', transform=cax.transAxes, ha='center', va='top', fontsize=FS_SMALL)
cax.text(1.0, -0.45, '1', transform=cax.transAxes, ha='center', va='top', fontsize=FS_SMALL)

lax = fig.add_axes([(L_IN + 0.10) / W, 0.10 / H, 1.60 / W, 0.22 / H])
lax.axis('off')
for k, p in enumerate([25, 50, 100]):
    lax.scatter([0.10 + 0.33 * k], [0.42], s=SMIN + (SMAX - SMIN) * p / 100.0, c=['#9A9A9A'],
                linewidths=0.18, edgecolors='#777777', transform=lax.transAxes, clip_on=False)
    lax.text(0.10 + 0.33 * k + 0.085, 0.42, str(p), transform=lax.transAxes, ha='left', va='center', fontsize=FS_SMALL)
lax.text(0.0, 1.02, '% expressing', transform=lax.transAxes, ha='left', va='bottom', fontsize=FS_SMALL)

fig.canvas.draw()
rend = fig.canvas.get_renderer()
def shrink(b, f=0.26):
    dy = (b.y1 - b.y0) * f / 2
    return Bbox([[b.x0, b.y0 + dy], [b.x1, b.y1 - dy]])
texts = ax.get_yticklabels() + list(cax.texts) + list(lax.texts)
bb = [shrink(t.get_window_extent(rend)) for t in texts]
ov = sum(1 for i in range(len(bb)) for j in range(i + 1, len(bb)) if bb[i].overlaps(bb[j]))
Wp, Hp = fig.get_size_inches() * fig.dpi
out = sum(1 for b in bb if b.x0 < -0.5 or b.y0 < -0.5 or b.x1 > Wp + 0.5 or b.y1 > Hp + 0.5)
axw_pt = ax.get_window_extent(rend).width * 72 / fig.dpi
print('\n[감사] 텍스트 겹침 %d · 이탈 %d · 계통 라벨 수직간격 %.1f pt' % (ov, out, (axw_pt / nl) / np.sqrt(2)))

fig.savefig(OUT + '/FigS2B_dotplot.tif', dpi=600, format='tiff', pil_kwargs={'compression': 'tiff_lzw'}, facecolor='white')
fig.savefig(OUT + '/FigS2B_dotplot.png', dpi=600, facecolor='white')
plt.close(fig)

zp = '/kaggle/working/out_revision_A8.zip'
with zipfile.ZipFile(zp, 'w', zipfile.ZIP_DEFLATED) as z:
    for f in sorted(os.listdir(OUT)):
        z.write(os.path.join(OUT, f), f)
print('\n저장 완료:', zp, '(%.1f MB)' % (os.path.getsize(zp) / 1e6))
