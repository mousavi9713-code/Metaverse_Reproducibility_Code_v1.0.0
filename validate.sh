#!/usr/bin/env bash
# Run from repository root. Output must be a new private directory.
set -euo pipefail
D=${1:?private input folder}
V=${2:?new private output folder}
python - "$D" <<'PY'
import pandas as pd,sys
from pathlib import Path
d=Path(sys.argv[1])
a=pd.read_csv(d/'scored_items_only.csv')
b=pd.read_csv(d/'Metaverse_25Item_Primary_Scored_Data.csv')
assert a.shape==(185,25) and b.ID.is_unique and b.PU4.isin(range(1,6)).all()
assert sorted(map(tuple,a.values))==sorted(map(tuple,b[a.columns].values))
print('Same multiset of 185 scored records. Identical order:',a.equals(b[a.columns]))
PY
mkdir "$V"
cp -R validation/. "$V/"
cp PLS_PIIT_PCR_sensitivity_reproducible.py "$V/input/original_python_model.py"
cp "$D/scored_items_only.csv" "$V/input/"
cd "$V"
bash run.sh
