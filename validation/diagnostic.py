# Observe the supplied function without changing its code or settings.
import sys,csv,numpy as np,pandas as pd
from input import original_python_model as orig
d=pd.read_csv("input/scored_items_only.csv")
for m,blocks,paths in [('25item',orig.FULL_BLOCKS,orig.PATHS),('reduced17',orig.BLOCKS5,orig.PATHS5)]:
 w=pd.read_csv('raw/'+m+'_weights.csv',index_col=0,float_precision='round_trip')
 history={}
 def trace(frame,event,arg):
  if frame.f_code is orig.pls_mode_a.__code__ and event=='line':
   loc=frame.f_locals
   if 'change' in loc and loc['weights'] is loc['new']:
    history[loc['it']+1]=(loc['change'],{k:v.copy() for k,v in loc['weights'].items()})
  return trace
 sys.settrace(trace)
 a=orig.pls_mode_a(d,blocks,paths)
 sys.settrace(None)
 print(m,'original iterations',a['iterations'])
 for i,(delta,v) in history.items():
  err=[];loads={}
  for k,cols in blocks.items():
   r=w.loc[k,cols].to_numpy()
   err.append(np.linalg.norm(v[k]-r/np.linalg.norm(r)))
   X=orig.zscore(d[cols].values)
   loads.update({k+':'+c:t for c,t in zip(cols,np.mean(X*orig.zscore(X@v[k])[:,None],axis=0))})
  print(i,'max L2 update',delta,'max L2 distance to normalized cSEM',max(err),'max loading difference to cSEM',max(abs(loads[r['key']]-float(r['csem_estimate'])) for r in csv.DictReader(open('Outer_Loading_Comparison.csv')) if r['model']==m))
 print('final maximum loading difference vs supplied reference',max(abs(loads[r['key']]-float(r['python_estimate'])) for r in csv.DictReader(open('Outer_Loading_Comparison.csv')) if r['model']==m))
