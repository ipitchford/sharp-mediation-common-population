"""Recreate Figure 1 from the MPP table. Python with matplotlib."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from examples import *
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':'#203044','axes.labelcolor':'#203044','xtick.color':'#203044','ytick.color':'#203044','pdf.fonttype':42})
a,b,q,p0,obs,p1=study(*tables()['MPP'])
fig,axes=plt.subplots(1,2,figsize=(7.05,2.87))
xx=[F(100+i,100) for i in range(171)]
for j,(ax,target,up) in enumerate(zip(axes,[p0,p1],[True,False])):
    ax.axhline(float(target),lw=1,color='#536071',ls=(0,(3,3)))
    ax.axvline(2,color='#b4b8c1',lw=1,zorder=-1)
    for method,color,lbl,ls in [('SW','#9e3a62','Published','-'),('sharp','#00655f','Sharp, one direction','-'),('both','#886021','Sharp, both directions','--')]:
        yy=[float(endpoint(a,b,q,k,up,method)) for k in xx]
        ax.plot(list(map(float,xx)),yy,color=color,label=lbl,lw=1.8,ls=ls)
        x0=float(thresh(a,b,q,target,obs,method)[1])
        ax.scatter(x0,float(target),s=26,c=color,edgecolors='white',linewidth=.8,zorder=5)
    ax.set_title(['A   Upper limit and direct null','B   Lower limit and indirect null'][j],loc='left',weight='bold',fontsize=10,color='#203044',pad=9)
    ax.set_xlim(1,2.7)
    ax.set_ylim(*[(.17,.26),(.117,.18)][j])
    ax.set_yticks([[.18,.20,.22,.24,.26],[.12,.14,.16,.18]][j])
    ax.yaxis.set_major_formatter(PercentFormatter(1,0))
    ax.set_xticks([1,1.5,2,2.5])
    ax.grid(axis='y',color='#edece7',lw=.6)
    ax.set_axisbelow(True)
    ax.text(1.02,float(target)+.002,['Control risk','Treated risk'][j],fontsize=8,color='#536071')
    for s in ax.spines.values():s.set_visible(False)
    ax.tick_params(length=0,pad=4)
    ax.set_xlabel('Common ratio cap',labelpad=4)
fig.subplots_adjust(left=.07,right=.986,top=.874,bottom=.272,wspace=.25)
fig.legend(*axes[0].get_legend_handles_labels(),ncol=3,frameon=False,loc='lower center',bbox_to_anchor=(.5,-.01),fontsize=8.8)
fig.savefig(Path(__file__).parent/'results'/'thresholds.pdf')
