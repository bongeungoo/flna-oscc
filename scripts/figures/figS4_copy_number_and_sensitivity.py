import sys as _s; _s.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from style import INK, ACCENT, COOL, GREY, MID
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
for f in ['LiberationSans-Regular','LiberationSans-Bold','LiberationSans-Italic']: font_manager.fontManager.addfont(f'/usr/share/fonts/truetype/liberation/{f}.ttf')

RED=ACCENT; BLUE=COOL; DK=INK; GR=MID
fig=plt.figure(figsize=(5.85, 5.60),dpi=600)
gs=fig.add_gridspec(2,2,width_ratios=[1.1,1],height_ratios=[1,1.18],left=0.125,right=0.975,top=0.95,bottom=0.155,wspace=0.45,hspace=0.50)
# (A) inferCNV score by lineage
ax=fig.add_subplot(gs[0,0])
c=pd.read_csv('A2/f878ed82-cnv_scores_all_cells.csv',index_col=0)
order=['Tumor','Fibroblast','Pericyte','Endothelial','Skeletal_muscle','Macrophage','T_cell','B_cell','Plasma','pDC']
data=[c.cnv_score[c.lineage==l].values*100 for l in order]
bp=ax.boxplot(data,positions=range(len(order)),widths=0.6,showfliers=False,whis=(5,95),patch_artist=True,medianprops=dict(color='black',lw=0.8),boxprops=dict(lw=0.6),whiskerprops=dict(lw=0.6),capprops=dict(lw=0.6))
for b,l in zip(bp['boxes'],order): b.set_facecolor('#F2C6B6' if l=='Tumor' else 'white')
ref=c.cnv_score[c.lineage!='Tumor']; thr=np.percentile(ref,99)*100
ax.axhline(thr,color=GR,lw=0.5,ls=(0,(2,2))); ax.text(len(order)-0.5,thr+0.03,'99th percentile of reference cells',ha='right',va='bottom',fontsize=5.5,color=GR)
ax.set_xticks(range(len(order))); ax.set_xticklabels([l.replace('_',' ') for l in order],rotation=45,ha='right',fontsize=6)
ax.set_ylabel('Inferred copy-number score\n(mean |log$_2$ ratio| $\\times$ 100)'); ax.spines[['top','right']].set_visible(False)
med=c.groupby('lineage').cnv_score.median()
ax.set_ylim(0,2.15); ax.set_title(f'median score: tumor {med["Tumor"]*100:.2f}, reference lineages {ref.median()*100:.2f}',fontsize=6.5,loc='left',pad=3)
# (B) CNV clusters: composition
ax=fig.add_subplot(gs[0,1])
k=pd.read_csv('A2/debccffc-cnv_clusters.csv').sort_values('tumor_frac',ascending=True).reset_index(drop=True)
y=np.arange(len(k))
ax.barh(y,k.tumor_frac*100,height=0.72,color=['#F2C6B6' if f>0.97 else 'white' for f in k.tumor_frac],edgecolor=INK,lw=0.6)
ax.set_yticks(y); ax.set_yticklabels([f'{int(c)} ({int(n_):,})' for c,n_ in zip(k.cnv_leiden,k.n)],fontsize=5.6)
ax.set_ylabel('Copy-number cluster (cells)',labelpad=2); ax.set_xlabel('Annotated tumor cells in cluster (%)')
ax.set_xlim(0,104); ax.set_xticks([0,25,50,75,100])
ax.axvline(97,color=MID,lw=0.5,ls=(0,(2,2)))
ntum=int(k.loc[k.tumor_frac>0.97,'n_tumor'].sum()) if 'n_tumor' in k.columns else None
ax.spines[['top','right']].set_visible(False); ax.tick_params(axis='y',length=0)
ax.set_title('shaded, 9 tumor-dominant clusters (≥97% tumor cells)',fontsize=5.8,loc='left',pad=4)

# (C) per-donor Spearman rho FLNA continuous vs core score
ax=fig.add_subplot(gs[1,0])
r=pd.read_csv('A3/e2c7090c-per_donor_rho_adhesion_score.csv').sort_values('rho_depth_adjusted')
y=np.arange(len(r))
ax.barh(y-0.2,r.rho_depth_adjusted,height=0.38,color='white',edgecolor=RED,lw=0.9,label='all tumor cells, depth-adjusted')
ax.barh(y+0.2,r.rho_within_detected,height=0.38,color='white',edgecolor=DK,lw=0.9,label='cells with detected $\\it{FLNA}$ only')
ax.set_yticks(y); ax.set_yticklabels([f'{d} ({n:,})' for d,n in zip(r.donor,r.n_cells)],fontsize=6); ax.axvline(0,color=GR,lw=0.5)
ax.set_xlabel('Spearman $\\rho$, $\\it{FLNA}$ expression vs core adhesion score'); ax.legend(frameon=False,fontsize=5.5,loc='upper left',bbox_to_anchor=(0.0,-0.235),ncol=1,labelspacing=0.3); ax.spines[['top','right']].set_visible(False); ax.tick_params(axis='y',length=0)
ax.set_title(f'positive in {int((r.rho_depth_adjusted>0).sum())} of {len(r)} donors',fontsize=6.5,loc='left',pad=3)
# (D) alternative FLNA definitions, key genes
ax=fig.add_subplot(gs[1,1])
a=pd.read_csv('A3/8e660c36-key_genes_alternative_cutoffs.csv',index_col=0)
genes=[g for g in ['TNC','COL17A1','COL7A1','ITGA3','ITGB4','ITGAV','LAMB3','LAMC1','COL4A2','COL4A1','VCL','TAGLN','ITGA5','LAMA3','ITGA6','LAMC2','CD44','SNAI2','FN1','COL1A1','CDH1'] if g in a.index]
y=np.arange(len(genes))[::-1]
defs=[('detected vs undetected (all tumor cells)','log2FC | detected_vs_undetected (original)','padj | detected_vs_undetected (original)','o',DK,0.25),
      ('median split within detected cells','log2FC | median split within detected','padj | median split within detected','s',RED,0),
      ('top vs bottom tertile within detected cells','log2FC | top vs bottom tertile within detected','padj | top vs bottom tertile within detected','^','#E07A4F',-0.25)]
for lab,cl,cp,mk,col,o in defs:
    v=a.loc[genes,cl].values; p=a.loc[genes,cp].values; sg=p<0.05
    ax.scatter(v[sg],y[sg]+o,marker=mk,s=13,facecolor=col,edgecolor=col,lw=0.6,zorder=3,label=lab); ax.scatter(v[~sg],y[~sg]+o,marker=mk,s=13,facecolor='white',edgecolor=col,lw=0.6,zorder=3)
ax.axvline(0,color=GR,lw=0.5); ax.set_yticks(y); ax.set_yticklabels(genes,style='italic',fontsize=5.6); ax.tick_params(axis='y',length=0); ax.set_ylim(-0.8,len(genes)-0.2)
ax.set_xlabel('log$_2$ fold change (cell level)'); ax.legend(loc='upper left',bbox_to_anchor=(-0.3,-0.2),ncol=1,fontsize=5.3,frameon=False,handletextpad=0.3,labelspacing=0.3)
ax.set_title('filled, adjusted $P$ < 0.05; open, not significant',fontsize=5.3,loc='left',color=MID,pad=4)
ax.spines[['top','right']].set_visible(False)
for a_,l,x in zip(fig.axes,'ABCD',[0.01,0.52,0.01,0.52]):
    bb=a_.get_position(); fig.text(x,bb.y1+0.015,l,fontsize=11,fontweight='bold',va='bottom')
fig.savefig('figs/Figure_S4.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'}); fig.savefig('figs/Figure_S4.png',dpi=130)
print('thr',round(thr,3)); print(r.round(3).to_string())
