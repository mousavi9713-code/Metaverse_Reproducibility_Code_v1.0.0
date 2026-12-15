"""Rebuild Table S12, Table 4 and archived S3 from aggregate estimates."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

def read(f):
    return pd.read_csv(f,float_precision='round_trip')

def build(root,out):
    out.mkdir(exist_ok=True,parents=True)
    v=root/'validation'
    r=read(v/'Bootstrap_Results.csv')
    s=read(v/'Numerical_Agreement_Summary.csv')
    a=s.sort_values('model',kind='stable').copy()
    a.loc[len(a)]=['Overall','All',s.n.sum(),s.max_abs.max(),np.nan,np.nan,*s.iloc[:,6:].sum()]
    a.to_csv(out/'S12_A.csv',index=False)
    panels=[('A. Absolute point-estimate differences',a)]
    for model,letter,n in [('25item','B',13),('reduced17','C',7)]:
        py=read(root/'python'/f'{model}_paths.csv')
        cs=r[r.model==model]
        assert len(py)==len(cs)==n and (py.valid==5000).all() and (cs.valid==5000).all()
        py['python_holm']=multipletests(py.p,method='holm')[1]
        assert np.allclose(py.python_holm,py.holm,rtol=0,atol=1e-14)
        z=py.merge(cs,on='path',validate='one_to_one',suffixes=('_py','_r'))
        assert len(z)==n
        z['agreement']=(z.python_holm<.05)==(z.p_holm<.05)
        z['python_sig']=z.python_holm<.05
        z['csem_sig']=z.p_holm<.05
        z['python_ci_excludes_zero']=z.lo*z.hi>0
        z['csem_ci_excludes_zero']=z.lower95*z.upper95>0
        z=z[['path','estimate','lower95','upper95','p_sign','p_holm','python_holm','agreement','python_sig','csem_sig','lo','hi','python_ci_excludes_zero','csem_ci_excludes_zero']]
        if n==13:
            py.insert(0,'H',[f'H{i+1}' for i in range(n)])
            z.insert(0,'H',py.H)
            f=read(root/'tables'/'25item_inner.csv')
            table=py.drop(columns='holm').merge(f,on='path',validate='one_to_one')
            table['significant']=table.python_holm<.05
            table.to_csv(out/'Table4.csv',index=False)
        z.to_csv(out/f'S12_{letter}.csv',index=False)
        panels.append((letter+'. '+model,z.iloc[:,:9 if n==13 else 8]))
    with open(out/'Table_S12.html','w',encoding='utf8') as f:
        f.write('<meta charset="utf-8"><style>body{font:15px Arial;color:#15304a;margin:3%}td,th{padding:5px 9px;text-align:right}th{background:#e5f3f2}table{border-collapse:collapse}tr:nth-child(even){background:#f4f7fa}</style><h2>Table S12. Independent software reproducibility</h2>')
        for title,t in panels:
            f.write('<h3>'+title+'</h3>')
            f.write(t.to_html(index=False,border=0,na_rep='—',float_format=(lambda x:f'{x:.2e}') if title.startswith('A') else (lambda x:f'{x:.5f}')))
        f.write('<p>Panels B and C show cSEM coefficients, nominal 95% percentile limits and empirical two-sided sign-tail and Holm p-values alongside Python Holm p-values. Separate 5,000-draw bootstraps. Agreement uses Holm p &lt; 0.05 within each model. R 4.5.0, cSEM 0.7.1. Model C is exploratory.</p>')
    arc=root/'archived'
    g=read(arc/'MGA_25.csv')
    assert np.allclose(g.Holm_p,multipletests(g.Permutation_p,method='holm')[1])
    for label,t in read(arc/'Group_Paths_25.csv').groupby('Group'):
        g=g.merge(t[['Path','CI_low','CI_high','p_empirical']].set_index('Path').add_prefix(label+'_'),left_on='Path',right_index=True,validate='one_to_one')
    g.to_csv(out/'S3_B_archived.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path('aggregate'))
    p.add_argument('--out',type=Path,default=Path('outputs'))
    args=p.parse_args()
    build(args.root,args.out)
