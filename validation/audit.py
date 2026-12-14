import pandas as pd,numpy as np,sys,matplotlib,reportlab
print(sys.version)
for p in (pd,np,matplotlib,reportlab):print(p.__name__,p.__version__)
def read(p):return pd.read_csv(p+'.csv',float_precision='round_trip')
d=read('input/scored_items_only')
assert d.shape==(185,25) and not d.isna().any().any()
x=(d-d.mean())/d.std()
for m,n in [('25item',13),('reduced17',7)]:
 def select(file):return read(file).query('model == @m').set_index('key')
 W=read('raw/'+m+'_weights').set_index('block')
 H=x[W.columns]@W.T
 assert np.max(abs(H.std()-1))<1e-12
 paths=select('Path_Coefficient_Comparison')
 err=[]
 for k,row in select('R2_Comparison').iterrows():
  keys=[a for a in paths.index if a.endswith('->'+k)]
  A=H[[a.split('->')[0] for a in keys]].values
  b=np.linalg.lstsq(A,H[k],rcond=None)[0]
  err.extend(abs(b-paths.loc[keys,'csem_estimate']))
  err.append(abs(1-np.var(H[k]-A@b)/np.var(H[k])-row.csem_estimate))
 for k,row in select('Outer_Loading_Comparison').iterrows():
  a,b=k.split(':');err.append(abs(H[a].corr(x[b])-row.csem_estimate))
 print(m,'independent arithmetic check of cSEM scores, max absolute error',max(err))
 assert max(err)<1e-12
 l=read('logs/'+m+'_draws')
 assert l.valid.all() and l.converged.all() and l[['warning','error','flips']].isna().all().all()
 t=read('Bootstrap_Results').query('model == @m').set_index('path')
 z=read('raw/'+m+'_paths').set_index('draw')
 assert z.shape==(5000,n) and list(z.columns)==list(t.index)==list(paths.index) and np.isfinite(z).all().all()
 assert np.array_equal(t.estimate,paths.csem_estimate)
 p=np.minimum(1,2*(1+np.minimum((z<=0).sum(),(z>=0).sum()))/5001).sort_values()
 h=(p*np.arange(n,0,-1)).cummax().clip(upper=1)
 for a,b in [(p,t.p_sign),(h,t.p_holm),(z.quantile(.025),t.lower95),(z.quantile(.975),t.upper95),(z.std(),t.se),(z.mean(),t['mean'])]:
  assert max(abs(a-b))<1e-12
 print(m,'verified',z.shape,'Holm < .05',sum(h<.05))
