"""Public checks. No individual records or private model objects are needed."""
from pathlib import Path
import tempfile,subprocess,sys
import pandas as pd
import numpy as np
from build_tables import read,build,multipletests

root=Path('aggregate')
v=root/'validation'
if not __debug__: raise RuntimeError('Assertions must be enabled')
refs=read('validation/input/python_reference.csv')
s=read(v/'Numerical_Agreement_Summary.csv')
keys=['model','metric','key']
for typ,n,file in [('path',20,'Path_Coefficient'),('loading',42,'Outer_Loading'),('R2',9,'R2')]:
    a=read(v/(file+'_Comparison.csv'))
    assert len(a)==n and (a.metric==typ).all() and not a.sign_adjusted.any()
    t=a.merge(refs,on=keys,validate='one_to_one')
    assert len(t)==n and (t.python_estimate_x==t.python_estimate_y).all()
    assert np.array_equal(a.csem_estimate-a.python_estimate,a.signed_difference)
    assert np.array_equal(abs(a.signed_difference),a.absolute_difference)
    for m,z in a.groupby('model'):
        b=s[(s.model==m)&(s.metric==typ)].iloc[0]
        u=z.absolute_difference
        assert np.allclose([u.max(),u.mean(),u.median()],[b.max_abs,b.mean_abs,b.median_abs],rtol=1e-14,atol=0)
        assert len(z)==b.n==b['le_0.0001']==b['le_0.001']==b['le_0.01']
assert len(refs)==71 and s.max_abs.max()<1.35e-11
for m,g in read(v/'Bootstrap_Results.csv').groupby('model'):
    p=np.minimum(1,2*(np.minimum(g.nonpositive,g.nonnegative)+1)/(g.valid+1))
    assert np.array_equal(p,g.p_sign)
    assert np.allclose(multipletests(p,method='holm')[1],g.p_holm,rtol=1e-14,atol=0)
    assert (g.p_holm<.05).sum()==(6 if m=='25item' else 7)
for f in (root/'python').glob('*_paths.csv'):
    a=read(f)
    assert (a.valid==5000).all() and np.allclose(a.holm,multipletests(a.p,method='holm')[1])
    assert np.allclose(a.p*5001/2,np.rint(a.p*5001/2)) or (a.p==1).any()
for n,pre in [(25,'MGA_25'),(26,'Sensitivity_MGA')]:
    a=read(root/'groups'/f'MGA_{n}item_reconstructed.csv')
    b=read(root/'archived'/(pre+'.csv'))
    assert (a.valid_permutations==5000).all() and list(a.path)==list(b.Path)
    assert np.allclose(a.holm_p_13_path_comparisons,multipletests(a.perm_p_two_sided,method='holm')[1])
    print(n,'MGA Holm classifications matching archived estimates:',int(((a.holm_p_13_path_comparisons<.05)==(b.Holm_p<.05)).sum()),'/ 13')
    g=read(root/'groups'/f'MGA_{n}item_subgroup_bootstrap.csv')
    assert (g.paramedical_valid_boot==5000).all() and (g.medical_valid_boot==(5000 if n==25 else 4998)).all()
    c=read(root/'groups'/f'MICOM_{n}item_reconstructed.csv')
    assert set(c.construct[c.composition_invariant])==({'BI','PU'} if n==25 else {'BI'})
with tempfile.TemporaryDirectory() as tmp:
    out=Path(tmp)
    build(root,out)
    for f in out.glob('*.csv'):
        pd.testing.assert_frame_equal(read(f),read(Path('generated')/f.name))
    for p in ['B','C']:
        z=read(out/f'S12_{p}.csv')
        assert z.agreement.all()
        print(p,'different nominal CI classifications:',list(z.path[z.python_ci_excludes_zero!=z.csem_ci_excludes_zero]))
    for f in v.glob('*Comparison.csv'):
        (out/f.name).write_bytes(f.read_bytes())
    subprocess.run([sys.executable,str(Path('validation/figure_s2.py').resolve())],cwd=out,check=True)
    assert (out/'Figure_S2.png').stat().st_size>10000
print('PASS: 71 point comparisons, 20 decisions, 7 Python bootstrap families, group checks and report tables.')
