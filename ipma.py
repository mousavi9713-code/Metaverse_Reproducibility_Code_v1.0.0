import argparse,pandas as pd,matplotlib.pyplot as plt
from pathlib import Path
from metaverse_full_structural_reanalysis import blocks_for,totals,pls_mode_a
p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--out',default='results');a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True);d=pd.read_csv(a.input)
for name in ['25item','reduced17']:
 b,p=blocks_for(name);m=pls_mode_a(d,b,p);t=totals(p,m['coefficients']);r=pd.DataFrame([{'construct':k,'importance':t[k,'BI'],'performance':(d[v].mean().mean()-1)*25} for k,v in b.items() if k!='BI']);r.to_csv(out/(name+'_IPMA.csv'),index=False);fig,ax=plt.subplots(figsize=(7,5));ax.scatter(r.performance,r.importance);ax.axvline(r.performance.mean(),ls='--',color='gray');ax.axhline(r.importance.mean(),ls='--',color='gray');
 for row in r.itertuples():ax.annotate(row.construct,(row.performance,row.importance),xytext=(5,5),textcoords='offset points')
 ax.set(xlabel='Observed performance (0–100)',ylabel='Standardized total effect on BI',title='Exploratory '+('reduced model' if name=='reduced17' else 'full model (PIIT/PCR exploratory)'));ax.margins(.18);fig.tight_layout();fig.savefig(out/(name+'_IPMA.png'),dpi=600);plt.close(fig)
