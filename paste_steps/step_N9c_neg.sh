#!/bin/bash
# Step N9c: where the small bio negatives of N9 are. Read-only analysis, run as a small batch job (nothing analytical on the login node)
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python; L=$P/WORK/ONLINE_NEST_R1/n9_bio/logs
cat > ~/n9c_neg.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting step N9c (small batch job, read-only, a few minutes): where the N9 bio negatives are.

N9 (3-day nested NPZD, job 57561896) ran clean with physics bit-identical to N8, but NO3 dipped to -0.017 in D1
(574 cell-records < -1e-3), -0.004 in D2 (148) and -0.002 in D0 (5), and O2 to -0.14 in D1 (8). The column clip
in step3d_t.F leaves every tracer step non-negative, so negatives written to history most likely come from what
AGRIF does after it (child boundary interpolation, which can overshoot) or from columns where the clip cannot act
(no positive mass left). This prints, per grid and tracer, how many cell-records are < -1e-3 and where they are:
distance to the grid edge in cells, s-level (0 = bottom), water depth, and the worst few points.
"""
import json
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

P = Path('/ibex/project/c2383/CROCO_SETUP')
HOME = P / 'WORK/ONLINE_NEST_R1'
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402

N9 = HOME / 'n9_bio'
rd = N9 / 'runs/bio' / json.loads((N9 / 'jobs.json').read_text())['bio']
for k, sfx in ((0, ''), (1, '.1'), (2, '.2')):
    g = n3.grid(rd / 'CROCO_FILES' / f'croco_grd.nc{sfx}')
    wet = g['mask_rho'] > 0
    M, L = wet.shape
    jj, ii = np.mgrid[0:M, 0:L]
    edge = np.minimum(np.minimum(jj, M - 1 - jj), np.minimum(ii, L - 1 - ii))
    with Dataset(rd / f'croco_his.nc{sfx}') as d:
        n = d.dimensions['time'].size
        for t in ('NO3', 'O2', 'CHLA', 'PHYTO'):
            hits = []
            for r in range(n):
                a = np.ma.filled(d[t][r], 0.)
                kk, y, x = np.nonzero((a < -1e-3) & wet[None])
                hits += [(float(a[q, j, i]), r, int(q), int(j), int(i)) for q, j, i in zip(kk, y, x)]
            if not hits:
                print(f'D{k} {t}: no cell < -1e-3', flush=True); continue
            e = np.array([edge[j, i] for _, _, _, j, i in hits]); lv = np.array([h[2] for h in hits])
            hh = np.array([g['h'][j, i] for _, _, _, j, i in hits])
            print(f'D{k} {t}: {len(hits)} cell-records < -1e-3 in {len({(h[3], h[4]) for h in hits})} columns; '
                  f'edge distance (cells) <=3: {(e <= 3).mean() * 100:.0f}%, <=10: {(e <= 10).mean() * 100:.0f}%, median {np.median(e):.0f}; '
                  f's-level median {np.median(lv):.0f} (0 bottom, 31 top), bottom 3 levels {(lv <= 2).mean() * 100:.0f}%, top 3 {(lv >= 29).mean() * 100:.0f}%; '
                  f'depth median {np.median(hh):.0f} m', flush=True)
            for v, r, q, j, i in sorted(hits)[:4]:
                print(f'    {v:+.4f} at hour {3 * r}, level {q}, {g["lon_rho"][j, i]:.4f}E {g["lat_rho"][j, i]:.4f}N, h {g["h"][j, i]:.0f} m, '
                      f'{edge[j, i]} cells from edge', flush=True)
PYEOF
echo "$(sha256sum ~/n9c_neg.py | cut -c1-16) (expected fb4463e12d0055fa)"
cp ~/n9c_neg.py $P/WORK/ONLINE_NEST_R1/n9c_neg.py
J=$(sbatch --parsable --job-name=ONEST_n9cneg --account=pi-foxmd --partition=batch --ntasks=1 --cpus-per-task=1 --mem=32G --time=00:30:00 \
    --output=$L/ONEST_n9cneg_%j.out --wrap="module purge; module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22; $PY -B $P/WORK/ONLINE_NEST_R1/n9c_neg.py")
echo "SUBMITTED n9c $J (about 5 min once started). Read the result with:"
echo "cut -c1-500 $L/ONEST_n9cneg_$J.out"
