import numpy as np,pandas as pd
from pathlib import Path
from metaverse_full_structural_reanalysis import blocks_for,totals,summary_stats
from PLS_PIIT_PCR_sensitivity_reproducible import pls_mode_a,holm
from Sampling_faculty_calibration_PLS_reproducible import pls,load_csv
import argparse
p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--out',default='results');a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True)
d=pd.read_csv(a.input);keys,x,fac,_=load_csv(a.input);keys.append("PU4");x=np.column_stack([x,d.PU4]);assert d.ID.is_unique and d[keys].isin(range(1,6)).all().all()
def fit_batch(X,w,blocks,paths):
 w=w/w.sum(axis=1,keepdims=True); W=w[:,:,None]; z=lambda v:(v-(v*W).sum(1,keepdims=True))/np.sqrt(((v-(v*W).sum(1,keepdims=True))**2*W).sum(1,keepdims=True))
 xx={k:z(X[:,:,[keys.index(i) for i in v]]) for k,v in blocks.items()}; ws={k:np.ones((len(X),len(v),1))/np.sqrt(len(v)) for k,v in blocks.items()}; parents={k:[a for a,b in paths if b==k] for k in blocks};children={k:[b for a,b in paths if a==k] for k in blocks}
 def reg(M,y):return np.linalg.solve(M.transpose(0,2,1)@(M*W),M.transpose(0,2,1)@(y*W))
 for it in range(500):
  yy={k:z(xx[k]@ws[k]) for k in blocks};new={}
  for k in blocks:
   inn=np.zeros_like(yy[k]);pr=parents[k]
   if pr:
    M=np.concatenate([yy[q] for q in pr],2);inn+=M@reg(M,yy[k])
   for c in children[k]:inn+=(yy[k]*yy[c]*W).sum(1,keepdims=True)*yy[c]
   v=(xx[k]*z(inn)*W).sum(1)[:,:,None];v/=np.linalg.norm(v,axis=1,keepdims=True);v*=np.where(v.mean(1,keepdims=True)<0,-1,1);new[k]=v
  delta=max(np.linalg.norm(new[k]-ws[k],axis=1).max() for k in blocks);ws=new
  if delta<1e-9:break
 else:raise RuntimeError('nonconvergence')
 yy={k:z(xx[k]@ws[k]) for k in blocks};co={};r2={}
 for k,pr in parents.items():
  if pr:
   M=np.concatenate([yy[q] for q in pr],2);v=reg(M,yy[k]);r2[k]=1-(((yy[k]-M@v)**2)*W).sum((1,2));co.update({(q,k):v[:,j,0] for j,q in enumerate(pr)})
 r2["loadings"]=np.concatenate([(xx[k]*yy[k]*W).sum(1) for k in blocks],1);return np.stack([co[q] for q in paths],1),r2
for name in ['25item','26item']:
 b,p=blocks_for(name);b={k:[i for i in v if not(name in ['24item','16item'] and i=='PE4')] for k,v in b.items()}
 for weighted in [False]:
  rng=np.random.default_rng(20261029);wt=np.where(fac=='Medicine',2191/98,913/87) if weighted else np.ones(len(d));ref=pls(x,keys,b,p,wt)[0] if weighted else pls_mode_a(d,b,p)['coefficients'];est,r=fit_batch(x[None],wt[None],b,p);assert np.max(np.abs(est[0]-[ref[q] for q in p]))<1e-7
  aa=np.where(fac=='Medicine')[0];bb=np.where(fac!='Medicine')[0];idx=np.array([np.r_[rng.choice(aa,len(aa)),rng.choice(bb,len(bb))] if weighted else rng.integers(0,len(d),len(d)) for _ in range(5000)]);arr=[];rr=[];ll=[]
  for ix in np.array_split(idx,100):
   v,r2=fit_batch(x[ix],wt[ix],b,p);arr.append(v);rr.append(r2['BI']);ll.append(r2['loadings'])
  arr=np.concatenate(arr);rr=np.concatenate(rr);assert np.isfinite(arr).all();rows=[]
  for j,q in enumerate(p):
   lo,hi,pv,n=summary_stats(est[0,j],arr[:,j]);rows.append(dict(path='->'.join(q),beta=est[0,j],lo=lo,hi=hi,p=pv,valid=n))
  tab=pd.DataFrame(rows);tab['holm']=holm(tab.p);label=name+('_weighted' if weighted else '');tab.to_csv(out/(label+'_paths.csv'),index=False);np.savez_compressed(out/(label+'_bootstrap.npz'),paths=arr,r2=rr,loadings=np.concatenate(ll));print(label,tab.to_string(index=False),flush=True)
