"""Perturb held-out BI responses. Predictions must remain unchanged."""
import sys
import pandas as pd
import numpy as np
from sklearn.model_selection import RepeatedKFold
import Comment4_fold_safe_PLS_predict as cv
d=pd.read_csv(sys.argv[1])
tr,te=next(RepeatedKFold(n_splits=10,n_repeats=10,random_state=20261029).split(d))
assert not set(tr)&set(te)
for name,(blocks,paths) in cv.MODELS.items():
    f=cv.pls_fit(d.iloc[tr],blocks,paths)
    t=d.iloc[te].copy()
    a=cv.predict_bi(t,f,blocks)
    t[blocks['BI']]=np.nan
    b=cv.predict_bi(t,f,blocks)
    assert np.isfinite(a).all() and np.array_equal(a,b)
    print(name,'held-out BI masking passed')
