import sys as _s; _s.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from style import INK, ACCENT, COOL, GREY, MID
import numpy as np, pandas as pd, openpyxl, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
for f in ['LiberationSans-Regular','LiberationSans-Bold','LiberationSans-Italic']: font_manager.fontManager.addfont(f'/usr/share/fonts/truetype/liberation/{f}.ttf')
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8,'axes.linewidth':0.8,'xtick.major.width':0.8,'ytick.major.width':0.8})
from scipy.stats import ttest_ind
wb=openpyxl.load_workbook('src/943c8347-1792480180523_CCK8.xlsx',data_only=True); ws=wb['CCK8']
rows=[r for r in ws.iter_rows(min_row=2,max_row=4,values_only=True)]
lab=[('HSC2','KO'),('HSC2','Vector'),('Ca9.22','KO'),('Ca9.22','Vector')]; times=[0,24,48,72]
ratio={}  # (cell,group) -> array reps x times of OD/blank
for j,(cl,g) in enumerate(lab):
    ratio[(cl,g)]=np.array([[rows[ri][ti*6+1+j]/rows[ri][ti*6] for ti in range(4)] for ri in range(3)])
fold={k:v/v[:,[0]] for k,v in ratio.items()}
fig,axes=plt.subplots(1,3,figsize=(5.85, 2.03),dpi=600,gridspec_kw={'width_ratios':[1.1,1,1]})
# (A) 24 h fold change bars, white fill black edge, points
ax=axes[0]; pos=[0,1,2.4,3.4]; keys=[('HSC2','Vector'),('HSC2','KO'),('Ca9.22','Vector'),('Ca9.22','KO')]
for p,k in zip(pos,keys):
    v=fold[k][:,1]; ax.bar(p,v.mean(),width=0.7,color='white',edgecolor='black',linewidth=0.9,zorder=2)
    ax.errorbar(p,v.mean(),yerr=v.std(ddof=1),color='black',capsize=3,lw=0.9,zorder=3)
    ax.scatter(np.full(3,p)+np.array([-0.15,0,0.15]),v,s=14,facecolor='white',edgecolor='black',linewidth=0.8,zorder=4)
for (a,b),y,cl in [((0,1),5.1,'HSC2'),((2.4,3.4),5.1,'Ca9.22')]:
    x1,x2=fold[(cl,'Vector')][:,1],fold[(cl,'KO')][:,1]; P=ttest_ind(x1,x2).pvalue
    ax.plot([a,a,b,b],[y-0.15,y,y,y-0.15],color='black',lw=0.8); ax.text((a+b)/2,y+0.08,'ns' if P>=0.05 else f'P = {P:.3f}',ha='center',va='bottom',fontsize=7)
    ax.text((a+b)/2,6.6,cl,ha='center',va='bottom',fontsize=8); ax.plot([a-0.35,b+0.35],[6.5,6.5],color='black',lw=0.8)
ax.set_xticks(pos); ax.set_xticklabels(['Vector','KO','Vector','KO']); ax.set_ylim(0,7.2); ax.set_yticks([0,2,4,6])
ax.set_ylabel('Cell growth at 24 h\n(fold change relative to 0 h)'); ax.spines[['top','right']].set_visible(False)
# (B),(C) time course per line
for ax,cl in zip(axes[1:],['HSC2','Ca9.22']):
    for g,mk,ls in [('Vector','o','-'),('KO','s','--')]:
        v=fold[(cl,g)]; m,s=v.mean(0),v.std(0,ddof=1)
        ax.errorbar(times,m,yerr=s,color='black',ls=ls,lw=0.9,capsize=2.5,marker=mk,ms=4.5,mfc='white' if g=='KO' else 'black',mec='black',label=g,zorder=3)
        for ri in range(3): ax.scatter(np.array(times)+(ri-1)*1.2,v[ri],s=7,color='black',alpha=0.45,lw=0,zorder=2)
    ax.set_xticks(times); ax.set_xlabel('Time (h)'); ax.set_title(cl,fontsize=8,pad=4); ax.spines[['top','right']].set_visible(False)
    ax.set_ylim(0,1.3*max((fold[(cl,'Vector')].mean(0)+fold[(cl,'Vector')].std(0,ddof=1)).max(),fold[(cl,'Vector')].max())); ax.legend(frameon=False,fontsize=7,loc='upper left',handlelength=2.2)
    P72=ttest_ind(fold[(cl,'Vector')][:,3],fold[(cl,'KO')][:,3]).pvalue
    ax.text(0.04,0.70,f'72 h: $P$ = {P72:.3f}',transform=ax.transAxes,fontsize=6.5,va='top')
for _ax in axes[1:]: _ax.set_ylabel('Cell growth\n(fold change relative to 0 h)')
for ax,l in zip(axes,'ABC'): ax.text(-0.36 if ax is axes[0] else -0.40,1.13,l,transform=ax.transAxes,fontsize=11,fontweight='bold',va='top')
fig.subplots_adjust(left=0.125,right=0.985,top=0.85,bottom=0.21,wspace=0.62)
fig.savefig('figs/Figure_S6.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'}); fig.savefig('figs/Figure_S6.png',dpi=150)
# report numbers
for k in keys: print(k,'24h fold',fold[k][:,1].round(2),'mean',fold[k][:,1].mean().round(2),'sd',fold[k][:,1].std(ddof=1).round(2))
for cl in ['HSC2','Ca9.22']: print(cl,'24h P',ttest_ind(fold[(cl,'Vector')][:,1],fold[(cl,'KO')][:,1]).pvalue.round(3),'72h P',ttest_ind(fold[(cl,'Vector')][:,3],fold[(cl,'KO')][:,3]).pvalue)
for k in keys: print(k,'72h fold mean',fold[k][:,3].mean().round(2),'sd',fold[k][:,3].std(ddof=1).round(2))
