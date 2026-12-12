"""Quick validation of generator output."""
import pyarrow.parquet as pq
import numpy as np
import glob, sys, os

sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
from .build_rows import COLUMN_NAMES, FORWARD_GROUPS

files = sorted(glob.glob('generator/output/sat_passes_chunk_*.parquet'))
print(f'Found {len(files)} chunk files')
if not files:
    print('NO OUTPUT FILES!'); sys.exit(1)

t = pq.read_table(files[0])
print(f'Columns: {len(t.column_names)}')
print(f'First file rows: {t.num_rows}')

df = t.to_pandas()
assert t.column_names == COLUMN_NAMES, 'Column mismatch!'
print(f'Column order: OK ({len(COLUMN_NAMES)} cols)')

for c in ['tle_index', 'pass_index']:
    assert str(df[c].dtype) == 'int64', f'{c} dtype={df[c].dtype}'
print('Key dtypes: OK')

fcols = [c for c in df.columns if c not in ('tle_index', 'pass_index')]
allfinite = np.isfinite(df[fcols].values).all()
print(f'All float finite: {allfinite}')

sa2ca2 = df['sin_Az']**2 + df['cos_Az']**2
se2ce2 = df['sin_El']**2 + df['cos_El']**2
print(f'sin_Az^2+cos_Az^2: min={sa2ca2.min():.15f} max={sa2ca2.max():.15f}')
print(f'sin_El^2+cos_El^2: min={se2ce2.min():.15f} max={se2ce2.max():.15f}')

r = np.sqrt(df['x_km']**2 + df['y_km']**2 + df['z_km']**2)
print(f'|r| range: [{r.min():.1f}, {r.max():.1f}] km')
v = np.sqrt(df['vx_km_s']**2 + df['vy_km_s']**2 + df['vz_km_s']**2)
print(f'|v| range: [{v.min():.3f}, {v.max():.3f}] km/s')

grp = df.groupby(['tle_index', 'pass_index']).size()
print(f'Rows per pass: min={grp.min()}, max={grp.max()}, mean={grp.mean():.1f}')

fwd_cols = [c for _, _, cols in FORWARD_GROUPS for c in cols]
bad = 0
for (ti, pi), g in df.groupby(['tle_index', 'pass_index']):
    for c in fwd_cols:
        if g[c].nunique() > 1:
            bad += 1; break
print(f'Passes with non-constant fwd targets: {bad} / {len(grp)}')

ok = (allfinite
      and sa2ca2.max() < 1 + 1e-10 and sa2ca2.min() > 1 - 1e-10
      and se2ce2.max() < 1 + 1e-10 and se2ce2.min() > 1 - 1e-10)
print()
print('ALL CHECKS PASSED' if ok else 'CHECKS FAILED')
