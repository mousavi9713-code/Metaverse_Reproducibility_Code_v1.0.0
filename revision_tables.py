"""Generate numeric S2/S8/S10 panels and structural diagnostics from private fits."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from metaverse_full_structural_reanalysis import blocks_for, fixed_score_f2
from metaverse_composite_diagnostics import fit_weights
from PLS_PIIT_PCR_sensitivity_reproducible import measurement, htmt_matrix, pls_mode_a

def build(source, root):
    d=pd.read_csv(source)
    dest=root/'tables'
    dest.mkdir(exist_ok=True)
    from scipy.stats import kruskal
    from statsmodels.stats.multitest import multipletests
    rows=[]
    for fac,g in d.groupby('Faculty_EN'):
        tests=[]
        for k,items in blocks_for('25item')[0].items():
            groups=[x[items].mean(axis=1) for _,x in g.groupby('Study_Category_EN')]
            H,p=kruskal(*groups)
            tests.append(dict(faculty=fac,construct=k,H=H,p=p))
        for test,padj in zip(tests,multipletests([t['p'] for t in tests],method='holm')[1]):
            rows.append(dict(**test,holm=padj))
    pd.DataFrame(rows).to_csv(dest/'omnibus.csv',index=False)
    counts=d.groupby(['Faculty_EN','Study_Category_EN']).size().rename('n').reset_index()
    counts['percent']=100*counts.n/counts.groupby('Faculty_EN').n.transform('sum')
    counts.to_csv(dest/'S11_private.csv',index=False)
    s10=[]
    r2=[]
    for name in ['25item','24item','reduced17','16item','26item']:
        base={'24item':'25item','16item':'reduced17'}.get(name,name)
        blocks,paths=blocks_for(base)
        if name!=base:
            blocks={k:[i for i in v if i!='PE4'] for k,v in blocks.items()}
        m=pls_mode_a(d,blocks,paths)
        scores=pd.DataFrame(fit_weights(d,blocks,paths)['scores'])
        meas=measurement(d,m,blocks).set_index('construct')
        fl=scores.corr()
        np.fill_diagonal(fl.values,np.sqrt(meas.AVE.values))
        fl.to_csv(dest/f'{name}_Fornell_Larcker.csv')
        ht=htmt_matrix(d,blocks)
        if name!=base:
            ht.to_csv(dest/f'{name}_HTMT.csv',index=False)
            meas.to_csv(dest/f'{name}_measurement.csv')
        inner=[]
        for target in m['r2']:
            f2=fixed_score_f2(d,blocks,paths,target)
            vif=np.diag(np.linalg.inv(scores[list(f2)].corr().values))
            for (k,v),vv in zip(f2.items(),vif):
                inner.append(dict(path=k+'->'+target,f2=v,inner_VIF=vv))
        pd.DataFrame(inner).to_csv(dest/f'{name}_inner.csv',index=False)
        if name in ['25item','26item']:
            cols=sum(blocks.values(),[])
            z=np.load(root/'extra'/f'{name}_bootstrap.npz')['loadings']
            assert z.shape==(5000,len(cols))
            cross=pd.concat([d[cols],scores],axis=1).corr().loc[cols,list(blocks)]
            cross.to_csv(dest/f'{name}_crossloadings.csv')
            rows=[]
            for k,items in blocks.items():
                for j in items:
                    lo,hi=np.quantile(z[:,cols.index(j)],[.025,.975])
                    rows.append(dict(construct=k,item=j,mean=d[j].mean(),sd=d[j].std(),
                        corrected_item_total=d[j].corr(d[[i for i in items if i!=j]].sum(axis=1)),
                        loading=m['loadings'][k][j],lower=lo,upper=hi))
            pd.DataFrame(rows).to_csv(dest/f'{name}_items.csv',index=False)
        if name=='26item':
            continue
        path=pd.read_csv(root/'python'/f'{name}_paths.csv').set_index('path').loc['PE->BI']
        h=ht[(ht.construct_A=='BI')&(ht.construct_B=='PE')].HTMT.item()
        s10.append(dict(model=name,**meas.loc['PE'].to_dict(),HTMT_PE_BI=h,
                        beta=path.beta,lo=path.lo,hi=path.hi,holm=path.holm,BI_R2=m['r2']['BI']))
        if name==base:
            a=np.load(root/'python'/f'{name}_weighted_bootstrap.npz')['r2']
            from Sampling_faculty_calibration_PLS_reproducible import load_csv,pls
            keys,x,fac,_=load_csv(source)
            w=np.where(fac=='Medicine',2191/98,913/87)
            weighted=pls(x,keys,blocks,paths,w)[1]
            r2.append(dict(model=name,BI_R2=m['r2']['BI'],weighted=weighted['BI'],
                           lower=np.quantile(a,.025),upper=np.quantile(a,.975)))
    pd.DataFrame(r2).to_csv(dest/'S8_R2.csv',index=False)
    pd.DataFrame(s10).to_csv(dest/'S10_PE4.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('root',type=Path)
    a=p.parse_args()
    build(a.source,a.root)
