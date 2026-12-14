"""Replay the medical subgroup draws for the 26-item reconstruction."""
import numpy as np
import pandas as pd
import sys
from metaverse_full_structural_reanalysis import blocks_for,pls_mode_a
d=pd.read_csv(sys.argv[1])
a,b=[np.flatnonzero(d.Faculty_EN==k) for k in ('Paramedical sciences','Medicine')]
assert (len(a),len(b))==(87,98)
rng=np.random.default_rng(20261029+101)
blocks,paths=blocks_for('26item')
valid=0
for j in range(1,5001):
    rng.choice(a,len(a),replace=True)
    ids=rng.choice(b,len(b),replace=True)
    try:
        pls_mode_a(d.iloc[ids],blocks,paths)
        valid+=1
    except (ValueError,RuntimeError,np.linalg.LinAlgError) as e:
        print(j,type(e).__name__,str(e))
print('Valid medical draws',valid)
