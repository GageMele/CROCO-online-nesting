#!/bin/bash
# Step N5c: read-only check of the N5 runs (did the child sponges act? how do the D2 surface jets start?), a few minutes on the login node
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n5c_diag.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting step N5c (login node, read-only, a few minutes): why the N5 runs came out as they did.

1. Did the child sponge settings take effect? 'all' (strong sponges) and 'blendsm' (N3 sponges) gave identical
   hourly numbers, so print what CROCO reported for the sponge and any unrecognised croco.in keywords, the sponge and
   viscosity keys compiled into the executable, and the D2 croco.in blocks.
2. How the D2 surface jets start (blendsm run, which blew up): per hour, the D2 cells with surface speed > 1.5 m/s:
   count, centre, share near an edge, depth, top-layer thickness, speed at the surface / mid-depth / bottom there,
   mean flow direction, wind stress and surface boundary-layer depth there.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

P = Path('/ibex/project/c2383/CROCO_SETUP')
HOME = P / 'WORK/ONLINE_NEST_R1'
N3 = HOME / 'n3_smoke'
N5 = HOME / 'n5_fix'
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n5_fix as n5  # noqa: E402


def sh(c, n=30):
    print('$', c[:200], flush=True)
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    out = (r.stdout + r.stderr).rstrip().splitlines()
    print('\n'.join(out[:n]) + (f'\n... ({len(out) - n} more lines)' if len(out) > n else ''), flush=True)


def runs():
    j = json.loads((N5 / 'jobs.json').read_text())
    jd = json.loads((N3 / 'day1/jobs.json').read_text())
    out = {'baseline': N3 / 'day1/day_ref' / f'run_{jd["day_ref"]}'}
    out.update({k: N5 / 'runs' / k / j[k] for k in ('sponge', 'blend', 'blendsm', 'all')})
    return out


def part1(rd):
    print('\n===== 1. sponge settings', flush=True)
    for name, d in rd.items():
        print(f'--- {name}: croco.out lines on sponge / unrecognised keywords (counted)', flush=True)
        sh(f'grep -i -E "sponge|unrecogn" {d}/croco.out | sed "s/  */ /g" | sort | uniq -c | head -20', 20)
    exe = Path((N3 / 'BUILD_EXE').read_text().strip()).parent
    sh(f'grep -E "SPONGE|VIS2|VIS4|DIF2|DIF4|ORLANSKI|AGRIF_OBC|AGRIF_FLUX|AGRIF_CONSERV|HADV|VADV|LMD_|BULK|SMAGO|CLIMAT|NUDG" '
       f'{exe}/EVIDENCE/compiled_cpp_macros.txt', 60)
    print('--- croco.in.2 of the all run (non-empty lines)', flush=True)
    sh(f'grep -v "^ *$" {rd["all"]}/croco.in.2 | cut -c1-110', 80)


def part2(rd):
    from netCDF4 import Dataset
    print('\n===== 2. how the D2 surface jets start (blendsm run)', flush=True)
    d = rd['blendsm']
    g = n3.grid(d / 'CROCO_FILES/croco_grd.nc.2')
    wet = g['mask_rho'] > 0
    edge = n5.edge_dist(wet.shape)
    sc, cs, s = n5.sgrid()
    print('hr  ncells  centre lon/lat   <=20 from edge  h p50  top layer m p50 | speed p50 surface / mid / bottom | mean u, v | '
          'wind stress p50 N/m2 | hbl p50 m', flush=True)
    with Dataset(d / 'croco_his.nc.2') as ds:
        names = ds.variables
        for r in range(ds.dimensions['time'].size):
            u = np.ma.filled(ds['u'][r], 0.); v = np.ma.filled(ds['v'][r], 0.)
            ur = np.zeros(u.shape[:1] + wet.shape); vr = np.zeros(ur.shape)
            ur[:, :, 1:-1] = .5 * (u[:, :, 1:] + u[:, :, :-1]); vr[:, 1:-1] = .5 * (v[:, 1:] + v[:, :-1])
            sp = np.hypot(ur, vr)
            fast = wet & (sp[-1] > 1.5)
            if not fast.any():
                print(f'{r:2d}  {0:6d}', flush=True); continue
            z = np.ma.filled(ds['zeta'][r], 0.)
            zw = n3.zlev(g['h'], z, sc, cs, s)
            top = (zw[-1] - zw[-2])[fast]
            N = sp.shape[0]
            tau = None
            if 'sustr' in names:
                su = np.ma.filled(ds['sustr'][r], 0.); sv = np.ma.filled(ds['svstr'][r], 0.)
                tr = np.zeros(wet.shape); tr[1:-1, 1:-1] = np.hypot(.5 * (su[1:-1, 1:] + su[1:-1, :-1]), .5 * (sv[1:, 1:-1] + sv[:-1, 1:-1]))
                tau = f'{np.median(tr[fast]):.3f}'
            hbl = f'{np.median(np.ma.filled(ds["hbl"][r], 0.)[fast]):.1f}' if 'hbl' in names else '-'
            print(f'{r:2d}  {int(fast.sum()):6d}  {g["lon_rho"][fast].mean():.4f} {g["lat_rho"][fast].mean():.4f}  '
                  f'{(edge[fast] <= 20).mean() * 100:5.0f}%  {np.median(g["h"][fast]):6.0f}  {np.median(top):6.2f} | '
                  f'{np.median(sp[-1][fast]):.2f} / {np.median(sp[N // 2][fast]):.2f} / {np.median(sp[0][fast]):.2f} | '
                  f'{ur[-1][fast].mean():+.2f}, {vr[-1][fast].mean():+.2f} | {tau or "-"} | {hbl}', flush=True)


if __name__ == '__main__':
    rd = runs()
    part1(rd)
    part2(rd)
PYEOF
echo "$(sha256sum ~/n5c_diag.py | cut -c1-16) (expected edaf4dbaaf8b4811)"
$PY -B ~/n5c_diag.py 2>&1 | cut -c1-400
