import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
for f in ['/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf','/usr/share/fonts/truetype/liberation/LiberationSans-Italic.ttf','/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf']: font_manager.fontManager.addfont(f)
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6,'pdf.fonttype':42})
RED='#B3350B'; BLUE='#3B5BA5'; GRAY='#C9C9C9'
d=pd.read_csv('src/c9a3f293-Fig2C_deg.csv'); d=d[d.gene!='FLNA'].copy()
d['y']=-np.log10(d.padj.clip(1e-300)); YCAP=111; XCAP=3.0
up=(d.padj<0.05)&(d.log2FC>0.25); dn=(d.padj<0.05)&(d.log2FC<-0.25)
W,H=1550/600,1390/600
fig=plt.figure(figsize=(W,H),dpi=600)
ax=fig.add_axes([(387-150)/1550,(3250-2998)/1390,(1586-387)/1550,(2998-1932)/1390])
def scat(m,c,z):
    x=d.log2FC[m].clip(-XCAP,XCAP); y=d.y[m].clip(upper=YCAP)
    inside=(d.log2FC[m].abs()<=XCAP)&(d.y[m]<=YCAP)
    ax.scatter(x[inside],y[inside],s=1.2,c=c,lw=0,zorder=z,rasterized=False)
    ax.scatter(x[~inside],y[~inside],s=4,marker='^',c=c,lw=0,zorder=z)
scat(~(up|dn),GRAY,1); scat(dn,BLUE,2); scat(up,RED,3)
ax.axvline(0,color='#999999',lw=0.4,ls=(0,(2,2)),zorder=0)
ax.set_xlim(-3.3,3.3); ax.set_ylim(-3,122); ax.set_xticks([-3,-2,-1,0,1,2,3]); ax.set_yticks(range(0,121,20))
ax.spines[['top','right']].set_visible(False); ax.tick_params(length=2,pad=1.5)
ax.set_xlabel('log$_2$ fold change ($\\it{FLNA}$-high vs $\\it{FLNA}$-low)',labelpad=2); ax.set_ylabel('$-$log$_{10}$ adjusted $\\it{P}$',labelpad=2)
ax.text(-3.2,YCAP+7,f'{int(dn.sum()):,} down',color=BLUE,fontsize=6.5,ha='left',va='center')
ax.text(0.35,YCAP+7,f'{int(up.sum())+1:,} up',color=RED,fontsize=6.5,ha='left',va='center')
lab={'TNC':(2.75,117),'COL17A1':(2.75,103),'COL7A1':(2.75,96),'ITGA6':(2.75,89),'ITGB4':(2.75,82),'ITGA3':(2.75,75),'LAMC2':(2.75,68),'LAMB3':(2.75,61),'LAMA3':(2.75,54),
     'CD44':(0.2,80.3),'TAGLN':(2.75,40),'COL4A2':(2.75,22),'COL4A1':(2.75,15),'ITGAV':(0.2,40),'VCL':(0.2,22),'LAMC1':(1.6,6)}
for g,(tx,ty) in lab.items():
    r=d[d.gene==g].iloc[0]; x=min(r.log2FC,XCAP); y=min(r.y,YCAP)
    ha='right' if tx<x else 'left'
    ax.annotate(g,(x,y),xytext=(tx,ty),fontsize=5.6,style='italic',ha=ha,va='center',zorder=6,arrowprops=dict(arrowstyle='-',lw=0.3,color='#555555',shrinkA=0,shrinkB=1.5),bbox=dict(boxstyle='square,pad=0.05',fc='white',ec='none',alpha=0.8))
import sys as _s; _s.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import leaders
_pt = lambda g: (min(d[d.gene==g].log2FC.iloc[0], XCAP), min(d[d.gene==g].y.iloc[0], YCAP))
print('leader lines checked:', leaders.check(ax, [(g, _pt(g), t) for g, t in lab.items()]))   # labelled points only: no crossing leaders, no leader near another labelled point
fig.savefig('figs/fig2C_panel.png',dpi=600,facecolor='white')
# splice
from PIL import Image
base=Image.open('src/7828785b-Figure_2.tif'); dpi=base.info.get('dpi',(600,600))
panel=Image.open('figs/fig2C_panel.png').convert('RGB'); print('panel size',panel.size)
panel=panel.resize((1550,1390))
new=base.convert('RGB'); new.paste(panel,(150,1860))
new.save('figs/Figure_2_rev.tif',dpi=dpi,compression='tiff_lzw')
new.crop((0,1780,1700,3250)).resize((850,735)).save('figs/fig2C_check.png')
print('saved')
