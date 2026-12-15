"""Rebuild S12 and Table 4 from newly computed outputs and audit against the release."""
from pathlib import Path
import sys,shutil
import pandas as pd
from build_tables import build,read
py,v,out=map(Path,sys.argv[1:4])
out.mkdir(parents=True,exist_ok=False)
for sub in ['python','tables','validation','archived']:
    (out/sub).mkdir()
    src={'python':py/'python','tables':py/'tables','validation':v,'archived':Path('aggregate/archived')}[sub]
    for f in (Path('aggregate')/sub).glob('*.csv'):
        source=src/f.name
        if f.name=='26item_paths.csv': source=py/'extra'/f.name
        shutil.copyfile(source,out/sub/f.name)
build(out,out/'generated')
for path in ['Table4.csv','S12_B.csv','S12_C.csv']:
    pd.testing.assert_frame_equal(read('generated/'+path),read(out/'generated'/path),check_exact=False,atol=1e-9,rtol=0)
a=read(out/'generated/S12_A.csv')
assert a.n.iloc[-1]==71 and a.max_abs.max()<=1e-4
print('Table 4 and S12 B/C match within 1e-9. Maximum absolute differences by group:')
print(a[['model','metric','max_abs']].to_string(index=False))
