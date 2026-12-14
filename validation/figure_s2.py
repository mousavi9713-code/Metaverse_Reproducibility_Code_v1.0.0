import pandas as pd,numpy as np, matplotlib.pyplot as plt
ink='#142D48';green='#00776D';rust='#B44824';muted='#465C70'
fig,axs=plt.subplots(1,3,figsize=(10,3.8))
for ax,metric,title in zip(axs,['Path_Coefficient','Outer_Loading','R2'],['Direct paths','Outer loadings','Endogenous R²']):
 df=pd.read_csv(metric+'_Comparison.csv',float_precision='round_trip')
 low,high=df.python_estimate.agg(['min','max']);pad=(high-low)*.09
 lim=[low-pad,high+pad]
 ax.plot(lim,lim,'--',lw=1,c=muted,label='Identity')
 for m,color,marker,size,label in [('25item',green,'o',60,'A · 25 items'),('reduced17',rust,'x',25,'B · 17 items')]:
  g=df[df.model==m];ax.scatter(g.python_estimate,g.csem_estimate,s=size,marker=marker,**({'facecolors':'none','edgecolors':color} if marker=='o' else {'color':color}),label=label)
 ax.set(xlim=lim,ylim=lim,aspect='equal',xlabel='Python reference')
 ax.set_title(f'{title}  (n = {len(df)})',fontsize=11,color=ink)
 ax.spines[['right','top']].set_visible(False);ax.grid(alpha=.15);ax.tick_params(labelsize=8)
axs[0].set_ylabel('cSEM estimate')
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False)
fig.subplots_adjust(left=.075,right=.985,wspace=.31,top=.9,bottom=.22)
fig.savefig('Figure_S2.png',dpi=300);fig.savefig('Figure_S2.pdf')
