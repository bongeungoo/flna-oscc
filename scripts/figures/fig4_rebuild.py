import pandas as pd
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.stats import ttest_ind, ttest_1samp
from PIL import Image, ImageDraw
for f in ['LiberationSans-Regular', 'LiberationSans-Bold']:
    font_manager.fontManager.addfont(f'/usr/share/fonts/truetype/liberation/{f}.ttf')
plt.rcParams.update({'font.family': 'Liberation Sans', 'font.weight': 'bold', 'axes.labelweight': 'bold'})
DPI = 600
def stars(p): return '****' if p < 0.0001 else '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'

def chart(out, px, groups, ylabel, yticks, ymax, brackets, headers=None, left=0.34, fs_px=42, lw_px=7):
    """px=(w,h) target pixels; groups=[(x,label,values)]; brackets=[((xa,xb),P,y)]; headers=[(xa,xb,text,y)]"""
    w, h = px
    fs = fs_px / DPI * 72; lw = lw_px / DPI * 72
    fig = plt.figure(figsize=(w / DPI, h / DPI), dpi=DPI)
    top = 0.80 if headers else 0.90
    ax = fig.add_axes([left, 0.115, 0.98 - left, top - 0.115])
    for x, lab, v in groups:
        v = np.asarray(v, float)
        ax.bar(x, v.mean(), width=0.62, color='white', edgecolor='black', linewidth=lw, zorder=2)
        ax.errorbar(x, v.mean(), yerr=v.std(ddof=1), color='black', capsize=fs*0.55, capthick=lw, lw=lw, zorder=3)
        ax.scatter(x + np.linspace(-0.13, 0.13, len(v)), v, s=(fs*0.42)**2, facecolor='black', edgecolor='black', linewidth=0, zorder=4)
    for (xa, xb), P, y in brackets:
        d = ymax * 0.022
        ax.plot([xa, xa, xb, xb], [y - d, y, y, y - d], color='black', lw=lw, zorder=5)
        ax.text((xa + xb) / 2, y + ymax * 0.012, stars(P), ha='center', va='bottom', fontsize=fs * 1.25, fontweight='bold')
    if headers:
        for xa, xb, t, y in headers:
            ax.plot([xa - 0.42, xb + 0.42], [y, y], color='black', lw=lw, clip_on=False, zorder=5)
            ax.text((xa + xb) / 2, y + ymax * 0.025, t, ha='center', va='bottom', fontsize=fs, fontweight='bold')
    ax.set_xticks([g[0] for g in groups]); ax.set_xticklabels([g[1] for g in groups], fontsize=fs, fontweight='bold')
    ax.set_yticks(yticks); ax.set_yticklabels([f'{t:g}' for t in yticks], fontsize=fs, fontweight='bold')
    ax.set_ylim(0, ymax); ax.set_xlim(groups[0][0] - 0.75, groups[-1][0] + 0.75)
    ax.set_ylabel(ylabel, fontsize=fs, fontweight='bold', labelpad=fs*0.35)
    ax.spines[['top', 'right']].set_visible(False)
    for s in ['left', 'bottom']: ax.spines[s].set_linewidth(lw)
    ax.tick_params(width=lw, length=fs*0.6, pad=fs*0.35)
    fig.savefig(out, dpi=DPI, facecolor='white'); plt.close(fig)

# ---------- data ----------
WH = {'HSC2': dict(v=[65.389, 56.693, 64.418], k=[15.360, 22.591, 15.699]),
      'Ca9.22': dict(v=[62.222, 69.042, 71.592], k=[47.208, 50.948, 42.446])}
MIG = {'HSC2': dict(v=[95.0, 107.1, 98.0], k=[13.4, 30.5, 11.0]),
       'Ca9.22': dict(v=[105.2, 101.2, 93.6], k=[5.7, 5.4, 4.4])}
INV = {'HSC2': dict(v=[83.6, 95.9, 120.5], k=[4.7, 10.0, 6.6]),
       'Ca9.22': dict(v=[98.0, 113.2, 88.8], k=[2.4, 0.7, 2.4])}
FL = pd.read_csv('calc/fig4A_flna_densitometry.csv', index_col=0).values.tolist()   # filamin A signal per lane (strongest lane of each film = 1)
N = np.array([np.array(r) / np.mean(r) for r in FL])
boxes = json.load(open('figs/_f4boxes.json'))
boxes['A'] = [1416, 87, 2665, 1013]
P = {}
# A
hv, hk, cv, ck = N[:, 1], N[:, 2], N[:, 4], N[:, 5]
P['A_HSC2'] = ttest_1samp(hk / hv, 1).pvalue; P['A_Ca9.22'] = ttest_1samp(ck / cv, 1).pvalue
b = boxes['A']
chart('figs/f4A.png', (b[2] - b[0], b[3] - b[1]),
      [(0, 'Vector', hv), (1, 'KO', hk), (2.4, 'Vector', cv), (3.4, 'KO', ck)],
      'Filamin A signal\n(normalized to blot mean)', [0, 0.5, 1.0, 1.5, 2.0], 2.45,
      [((0, 1), P['A_HSC2'], 1.92), ((2.4, 3.4), P['A_Ca9.22'], 1.96)],
      headers=[(0, 1, 'HSC2', 2.36), (2.4, 3.4, 'Ca9.22', 2.36)], left=0.30, fs_px=46, lw_px=7)
# B1, B2
for key, cl in [('B1', 'HSC2'), ('B2', 'Ca9.22')]:
    v, k = WH[cl]['v'], WH[cl]['k']; p = ttest_ind(v, k).pvalue; P[key] = p
    b = boxes[key]
    chart(f'figs/f4{key}.png', (b[2] - b[0], b[3] - b[1]),
          [(0, 'Vector', v), (1, 'KO', k)], 'Wound closure (%)', [0, 20, 40, 60, 80], 88,
          [((0, 1), p, 80)], left=0.33, fs_px=44, lw_px=7)
# C, D
for key, D_, ylab in [('C', MIG, 'Relative migratory ability\n(% of control)'), ('D', INV, 'Relative invasive ability\n(% of control)')]:
    g = [(0, 'Vector', D_['HSC2']['v']), (1, 'KO', D_['HSC2']['k']), (2.4, 'Vector', D_['Ca9.22']['v']), (3.4, 'KO', D_['Ca9.22']['k'])]
    pH = ttest_ind(D_['HSC2']['v'], D_['HSC2']['k']).pvalue; pC = ttest_ind(D_['Ca9.22']['v'], D_['Ca9.22']['k']).pvalue
    P[key + '_HSC2'] = pH; P[key + '_Ca9.22'] = pC
    b = boxes[key]
    chart(f'figs/f4{key}.png', (b[2] - b[0], b[3] - b[1]), g, ylab, [0, 50, 100, 150], 172,
          [((0, 1), pH, 136), ((2.4, 3.4), pC, 136)],
          headers=[(0, 1, 'HSC2', 164), (2.4, 3.4, 'Ca9.22', 164)], left=0.22, fs_px=46, lw_px=7)
# ---------- splice ----------
base = Image.open('src/a5fe3567-Figure_4.tif').convert('RGB'); dpi = base.info.get('dpi', (600, 600))
for key in ['A', 'B1', 'B2', 'C', 'D']:
    x0, y0, x1, y1 = boxes[key]
    ImageDraw.Draw(base).rectangle([x0 - 6, y0 - 6, x1 + 6, y1 + 6], fill='white')
    p = Image.open(f'figs/f4{key}.png').convert('RGB').resize((x1 - x0, y1 - y0))
    base.paste(p, (x0, y0))
base.save('figs/Figure_4.tif', dpi=dpi, compression='tiff_lzw')
base.resize((base.size[0] // 4, base.size[1] // 4)).save('figs/Figure_4.png')
print({k: round(v, 5) for k, v in P.items()})
for cl in ['HSC2', 'Ca9.22']:
    for nm, D_ in [('wound', WH), ('mig', MIG), ('inv', INV)]:
        v, k = np.array(D_[cl]['v']), np.array(D_[cl]['k'])
        print(cl, nm, f'{v.mean():.1f}±{v.std(ddof=1):.1f}', f'{k.mean():.1f}±{k.std(ddof=1):.1f}', f'P={ttest_ind(v,k).pvalue:.5f}')
