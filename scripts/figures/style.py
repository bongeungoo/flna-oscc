import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
for f in ['LiberationSans-Regular','LiberationSans-Bold','LiberationSans-Italic']:
    font_manager.fontManager.addfont(f'/usr/share/fonts/truetype/liberation/{f}.ttf')
INK='#2A2A2A'; ACCENT='#B3350B'; COOL='#3B5BA5'; GREY='#C9C9C9'; MID='#777777'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'text.color':INK,
 'axes.labelcolor':INK,'axes.edgecolor':INK,'xtick.color':INK,'ytick.color':INK,
 'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6,
 'xtick.major.size':2.5,'ytick.major.size':2.5,'legend.labelcolor':INK,'pdf.fonttype':42})
W_FULL=5.85   # printed width in the supplementary document
