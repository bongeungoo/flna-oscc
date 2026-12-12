import sys as _s; _s.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from style import INK, ACCENT, COOL, GREY, MID
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.stats import spearmanr
for f in ['LiberationSans-Regular','LiberationSans-Bold','LiberationSans-Italic']: font_manager.fontManager.addfont(f'/usr/share/fonts/truetype/liberation/{f}.ttf')

RED=ACCENT; BLUE=COOL; GRAY=GREY; DK=INK
cell=pd.read_csv('src/c9a3f293-Fig2C_deg.csv',index_col=0)
clean=pd.read_csv('A4/61b063aa-clean_matched_cell_level_deg.csv',index_col=0)
pb=pd.read_csv('A7/pseudobulk_all_deg.csv',index_col=0); pbc=pd.read_csv('A7/pseudobulk_clean_deg.csv',index_col=0)
flags=pd.read_csv('A4/abc57033-tumor_cells_doublet_flags.csv',index_col=0)
core=['TNC','COL17A1','COL7A1','ITGA3','ITGB4','ITGAV','LAMB3','LAMC1','COL4A2','COL4A1','VCL','TAGLN']
border=['ITGA5','LAMA3','ITGA6','LAMC2','CD44','SNAI2','ITGB1']
dropped=['FN1','COL1A1','COL1A2','SPARC','VIM','TWIST2']
fig=plt.figure(figsize=(5.85, 5.50),dpi=600)
gs=fig.add_gridspec(2,2,width_ratios=[1,1.15],height_ratios=[1.25,0.95],left=0.105,right=0.975,top=0.95,bottom=0.115,wspace=0.42,hspace=0.62)
# ---- (A) cell-level vs pseudobulk log2FC ----
ax=fig.add_subplot(gs[0,0])
sig=cell[(cell.padj<0.05)&(cell.log2FC.abs()>0.25)&(cell.index!='FLNA')]
m=sig[['log2FC']].join(pb[['log2FoldChange','padj']],how='inner').rename(columns={'log2FC':'c','log2FoldChange':'p'})
rho=spearmanr(m.c,m.p).correlation
ns=m[m.padj>=0.05]; s=m[m.padj<0.05]
ax.scatter(ns.c.clip(-3,3),ns.p.clip(-3,3),s=2,c=GRAY,lw=0,zorder=1,label='not significant at donor level')
ax.scatter(s.c.clip(-3,3),s.p.clip(-3,3),s=2.5,c=DK,lw=0,zorder=2,label='adjusted $P$ < 0.05 at donor level')
for g,c,mk in [(core,RED,'o'),(dropped,BLUE,'s')]:
    gg=[x for x in g if x in m.index]; ax.scatter(m.loc[gg,'c'].clip(-3,3),m.loc[gg,'p'].clip(-3,3),s=14,facecolor='white',edgecolor=c,marker=mk,lw=0.9,zorder=4)
labpos={'TNC':(1.2,2.9),'TAGLN':(2.6,2.3),'COL17A1':(0.1,2.4),'COL7A1':(0.1,1.9),'VCL':(-0.6,0.9),'FN1':(2.7,-0.5),'COL1A1':(2.1,-1.0),'COL1A2':(0.9,-1.4),'SPARC':(2.9,0.85),'VIM':(2.9,0.1),'TWIST2':(1.5,-0.6)}
for x,(tx,ty) in labpos.items():
    c=RED if x in core else BLUE
    ax.annotate(x,(min(m.loc[x,'c'],3),m.loc[x,'p']),xytext=(tx,ty),fontsize=5.2,style='italic',color=c,ha='center',va='center',zorder=5,arrowprops=dict(arrowstyle='-',lw=0.35,color=c,shrinkA=0,shrinkB=1.5))
ax.axhline(0,color=MID,lw=0.4); ax.axvline(0,color=MID,lw=0.4); ax.plot([-3,3],[-3,3],color=MID,lw=0.4,ls=(0,(2,2)))
ax.set_xlim(-3.2,3.2); ax.set_ylim(-3.2,3.2)
import leaders; print('S5A leader lines checked:', leaders.check(ax, [(x, (min(m.loc[x,'c'],3), m.loc[x,'p']), t) for x, t in labpos.items()]))   # labelled points only: no crossing leaders, no leader near another labelled point
ax.set_xlabel('log$_2$ fold change, cell level (Fig. 2C)'); ax.set_ylabel('log$_2$ fold change, donor-level pseudobulk')
ax.text(0.03,0.97,f'Spearman $\\rho$ = {rho:.2f}\n{len(s):,} of {len(m):,} genes\nsignificant at the\ndonor level',transform=ax.transAxes,va='top',ha='left',fontsize=6)
ax.legend(loc='upper left',bbox_to_anchor=(-0.02,-0.155),ncol=2,fontsize=5.2,frameon=False,handletextpad=0.3,markerscale=2.5,columnspacing=1.0)
ax.spines[['top','right']].set_visible(False)
# ---- (B) key-gene forest across four analyses ----
ax=fig.add_subplot(gs[0,1])
genes=core+border+dropped; y=np.arange(len(genes))[::-1]
cols=[('cell level','c',cell.log2FC,cell.padj,'o',DK),('cell level, cleaned','clean',clean.log2FC_clean,clean.padj_clean,'^','#777777'),
      ('pseudobulk','pb',pb.log2FoldChange,pb.padj,'o',RED),('pseudobulk, cleaned','pbc',pbc.log2FoldChange,pbc.padj,'^','#E07A4F')]
off=[0.3,0.1,-0.1,-0.3]
for (lab,_,l2,pa,mk,col),o in zip(cols,off):
    v=l2.reindex(genes).values; p=pa.reindex(genes).values; sg=p<0.05
    ax.scatter(v[sg],y[sg]+o,marker=mk,s=14,facecolor=col,edgecolor=col,lw=0.6,zorder=3,label=lab)
    ax.scatter(v[~sg],y[~sg]+o,marker=mk,s=14,facecolor='white',edgecolor=col,lw=0.6,zorder=3)
ax.axvline(0,color=MID,lw=0.5); 
for yy in y[len(core)-1::len(core)][:1]: pass
ax.axhline(y[len(core)-1]-0.5,color=GREY,lw=0.5,ls=(0,(2,2))); ax.axhline(y[len(core)+len(border)-1]-0.5,color=GREY,lw=0.5,ls=(0,(2,2)))
ax.set_yticks(y); ax.set_yticklabels(genes,style='italic',fontsize=5.4); ax.set_ylim(-0.8,len(genes)-0.2)
ax.set_xlabel('log$_2$ fold change ($\\it{FLNA}$-high vs $\\it{FLNA}$-low)'); ax.set_xlim(-1.3,4.1)
for lab_,i0,i1,col_ in [('core\nadhesion\nset',0,len(core),RED),('other\nkey\ngenes',len(core),len(core)+len(border),'#555555'),('matrix,\nmesen-\nchymal',len(core)+len(border),len(genes),BLUE)]:
    ax.text(4.05,(y[i0]+y[i1-1])/2,lab_,ha='right',va='center',fontsize=5.5,color=col_,linespacing=1.1)
ax.legend(loc='upper left',bbox_to_anchor=(-0.16,-0.2),ncol=2,fontsize=5,frameon=False,handletextpad=0.3,columnspacing=0.8); ax.set_title('filled, adjusted $P$ < 0.05; open, not significant',fontsize=5.3,loc='left',color=MID,pad=4)
ax.spines[['top','right']].set_visible(False); ax.tick_params(axis='y',length=0)
# ---- (C) stromal-signature co-expression by donor and group ----
ax=fig.add_subplot(gs[1,0])
t=flags.groupby(['sample','FLNA_group']).stromal_coexpr.mean().unstack()*100; n=flags.groupby(['sample','FLNA_group']).size().unstack()
t=t.loc[sorted(t.index)]; x=np.arange(len(t)); w=0.38
ax.bar(x-w/2,t['high'],w,color='white',edgecolor=RED,lw=0.8,label='$\\it{FLNA}$-high'); ax.bar(x+w/2,t['low'],w,color='white',edgecolor=BLUE,lw=0.8,label='$\\it{FLNA}$-low')
ax.set_xticks(x); ax.set_xticklabels(t.index,rotation=90,fontsize=6); ax.set_ylabel('Tumor cells co-expressing $\\geq$2 of\n$\\it{COL1A1}$, $\\it{COL1A2}$, $\\it{DCN}$, $\\it{LUM}$ (%)')
ax.legend(frameon=False,fontsize=6,loc='upper right'); ax.spines[['top','right']].set_visible(False)
tot=flags.groupby('FLNA_group').stromal_coexpr.mean()*100
ax.set_ylim(0,75); ax.text(0.30,0.80,f'all donors: high {tot["high"]:.1f}%, low {tot["low"]:.1f}%',transform=ax.transAxes,va='top',fontsize=6)
# ---- (D) per-donor core adhesion score, high minus low ----
ax=fig.add_subplot(gs[1,1])
o=pd.read_csv('A6/oral_all_matched_core_score_by_donor.csv',index_col=0); nn=pd.read_csv('A6/nonoral_all_matched_core_score_by_donor.csv',index_col=0)
site=pd.read_csv('A6/donor_site_SuppTable1_Kurten2021.csv',index_col=0)
d=pd.concat([o,nn]); d=d[d.delta.notna()]; d['site']=site.loc[d.index,'site']; d=d.sort_values('delta',ascending=True)
ncell=pd.read_csv('A6/matched_cells_by_donor_site.csv',index_col=0)
yy=np.arange(len(d)); colr=[RED if s=='Oral cavity' else DK for s in d.site]
ax.barh(yy,d.delta,color='white',edgecolor=colr,lw=0.9,height=0.65)
ax.set_yticks(yy); ax.set_yticklabels([f'{i} ({ncell.loc[i,"high"]+ncell.loc[i,"low"]:,})' for i in d.index],fontsize=6)
ax.axvline(0,color=MID,lw=0.5); ax.set_xlabel('Core adhesion set, $\\it{FLNA}$-high minus $\\it{FLNA}$-low\n(mean log-normalized expression of 12 genes)')
from matplotlib.patches import Patch
ax.legend(handles=[Patch(facecolor='white',edgecolor=RED,label='oral cavity'),Patch(facecolor='white',edgecolor=DK,label='larynx or oropharynx')],frameon=False,fontsize=6,loc='lower right')
ax.set_title(f'positive in {int((d.delta>0).sum())} of {len(d)} donors',fontsize=6.5,loc='left',pad=3)
ax.spines[['top','right']].set_visible(False); ax.tick_params(axis='y',length=0)
for a,l,dx in zip(fig.axes,'ABCD',[-0.2,-0.22,-0.2,-0.28]): a.text(dx,1.04,l,transform=a.transAxes,fontsize=11,fontweight='bold',va='bottom')
fig.savefig('figs/Figure_S5.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'}); fig.savefig('figs/Figure_S5.png',dpi=130)
print('rho',round(rho,3),'n',len(m),'sig',len(s)); print(t.round(1)); print(d[['delta','site']].round(3))
