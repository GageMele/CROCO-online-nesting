#!/bin/bash
# Step N3e: where the fast currents are in the stable N3c run, then two 1-model-day runs (D1 dt 5 s and 10 s, D2 dt 1.67 s)
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n3e_day.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N3e: where the fast currents are, and two 1-model-day runs.

    PY -B n3e_day.py submit    login node: speed analysis of the N3c d2dt167 run, then queue the two 1-day runs
    PY -B n3e_day.py speeds RUN_DIR [RUN_DIR ...]   speed analysis of any finished run
    PY -B n3e_day.py status    job states, results, checks, speed analysis of the 1-day runs

N3c result: D2 is stable with time refinement 3 (dt 1.67 s); D2 NDTFAST 45 crashed at the first step (malloc
error, dropped); D0 > D1 alone is stable. D1 reached 2.95 m/s and D2 2.69 m/s, so first see where and whether it grows.

Two 1-model-day runs (1 July 2024), each 96 ranks (12 x 8) on one Turin node, hourly history and energy lines:
  day_ref    D1 dt 5 s (refinement 12), D2 dt 1.67 s (refinement 3)   - the N3c d2dt167 setup, 12 times longer
  day_d1dt10 D1 dt 10 s (refinement 6), D2 dt 1.67 s (refinement 6)   - same D2 step, half the D1 steps (cheaper)
Everything is written under WORK/ONLINE_NEST_R1/n3_smoke/day1.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

P = Path('/ibex/project/c2383/CROCO_SETUP')
HOME = P / 'WORK/ONLINE_NEST_R1'
N3 = HOME / 'n3_smoke'
V = N3 / 'variants'
D = N3 / 'day1'
PY = P / 'ENVS/croco_pyenv/bin/python'
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n3c_variants as n3c  # noqa: E402

RUNS = {  # name: (D1 time refinement, D1 dt, D2 time refinement in D1, D2 dt)
    'day_ref': (12, '5', 3, '1.66666666666667'),
    'day_d1dt10': (6, '10', 6, '1.66666666666667'),
}


def configs(name):
    r1, dt1, r2, dt2 = RUNS[name]
    src, d = V / 'd2dt167', D / name
    d.mkdir(parents=True, exist_ok=True)
    log = []
    fx = (src / 'AGRIF_FixedGrids.in').read_text().split('\n')
    n3.req([x.strip() for x in (fx[0], fx[2], fx[4])] == ['1', '1', '0'], 'unexpected AGRIF_FixedGrids.in')
    fx[1] = fx[1].rsplit(None, 2)[0] + f'  {r1}  {r1}'
    fx[3] = fx[3].rsplit(None, 2)[0] + f'  {r2}  {r2}'
    (d / 'AGRIF_FixedGrids.in').write_text('\n'.join(fx[:5]) + f'\n# {name} (n3e_day.py)\n')
    log.append(f'{name} AGRIF_FixedGrids.in: ' + ' / '.join(x.strip() for x in fx[:5]))
    per_min = {0: 1, 1: r1, 2: r1 * r2}  # steps per model minute (D0 dt 60 s)
    for lev, sfx, dt in ((0, '', '60'), (1, '.1', dt1), (2, '.2', dt2)):
        lines = (src / f'croco.in{sfx}').read_text().split('\n')
        n = per_min[lev]
        for h, nw in (('time_stepping:', [f'{1440 * n} {dt} 30 {60 * n}']), ('history:', [f'T {60 * n} 0', f'croco_his.nc{sfx}'])):
            old = n3.block(lines, h, nw)
            log.append(f'{name} D{lev} {h:15s} {" | ".join(old)} -> {" | ".join(nw)}')
        (d / f'croco.in{sfx}').write_text('\n'.join(lines))
    return log


def speeds(run_dir, top=4):
    """Per history record and grid: the fastest wet cell (any level), where it is, and how many cells exceed 1.5 m/s."""
    from netCDF4 import Dataset
    run_dir = Path(run_dir)
    print(f'\n--- speeds in {run_dir}', flush=True)
    for lev, sfx in ((0, ''), (1, '.1'), (2, '.2')):
        f = run_dir / f'croco_his.nc{sfx}'
        if not f.exists():
            continue
        g = n3.grid(run_dir / 'CROCO_FILES' / f'croco_grd.nc{sfx}')
        m = g['mask_rho'][1:-1, 1:-1] > 0
        M, L = g['h'].shape
        print(f'D{lev} ({L} x {M} rho points): record, model hour, max speed m/s, level (0 = bottom), lon, lat, h m, '
              f'cells to boundary, wet cells > 1.5 m/s, max |zeta| m', flush=True)
        with Dataset(f) as ds:
            t0 = float(ds['scrum_time'][0]) if 'scrum_time' in ds.variables else float(ds['time'][0])
            for r in range(ds.dimensions['time'].size):
                tt = float(ds['scrum_time'][r]) if 'scrum_time' in ds.variables else float(ds['time'][r])
                u = np.ma.filled(ds['u'][r], 0.).astype('f4'); v = np.ma.filled(ds['v'][r], 0.).astype('f4')
                z = np.ma.filled(ds['zeta'][r], 0.).astype('f4')
                uc = 0.5 * (u[:, 1:-1, :-1] + u[:, 1:-1, 1:]); vc = 0.5 * (v[:, :-1, 1:-1] + v[:, 1:, 1:-1])
                s = np.where(m[None], np.hypot(uc, vc), 0.)
                smax = s.max(axis=0)
                k, j, i = np.unravel_index(int(np.argmax(s)), s.shape)
                J, I = j + 1, i + 1
                nfast = int((smax > 1.5).sum())
                print(f'  {r:3d} {(tt - t0) / 3600:6.2f} {s[k, j, i]:6.2f} k{k:2d} {g["lon_rho"][J, I]:.4f} {g["lat_rho"][J, I]:.4f} '
                      f'{g["h"][J, I]:7.1f} {min(J, I, M - 1 - J, L - 1 - I):4d} {nfast:7d} {np.abs(z[1:-1, 1:-1][m]).max():6.3f}', flush=True)
                if r == ds.dimensions['time'].size - 1:
                    print(f'  last record, the {top} fastest separate places (more than 10 cells apart):')
                    flat = np.argsort(smax, axis=None)[::-1]
                    seen = []
                    for q in flat[:20000]:
                        jj, ii = np.unravel_index(int(q), smax.shape)
                        if any(abs(jj - a) <= 10 and abs(ii - b) <= 10 for a, b in seen):
                            continue
                        seen.append((jj, ii))
                        print(f'    {smax[jj, ii]:5.2f} m/s at {g["lon_rho"][jj + 1, ii + 1]:.4f} E {g["lat_rho"][jj + 1, ii + 1]:.4f} N, '
                              f'h {g["h"][jj + 1, ii + 1]:.1f} m, {min(jj + 1, ii + 1, M - 2 - jj, L - 2 - ii)} cells to boundary')
                        if len(seen) == top:
                            break


def submit():
    js = D / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    j3 = json.loads((V / 'jobs.json').read_text())
    speeds(V / 'd2dt167' / f'run_{j3["d2dt167"]}')
    log = []
    for name in RUNS:
        log += configs(name)
    print('\n'.join(log), flush=True)
    (D / 'logs').mkdir(parents=True, exist_ok=True)
    import shutil
    me = HOME / 'n3e_day.py'
    shutil.copyfile(Path(__file__).resolve(), me)
    s = D / 'run_day.slurm'
    s.write_text(n3c.RUN.replace('@V@', str(D)).replace('@N3@', str(N3)).replace('@NB@', str(n3.nb32_run()))
                 .replace('@MODULES@', MODULES).replace('@PY@', str(PY)).replace('@ME@', str(HOME / 'n3c_variants.py'))
                 .replace('@HOURS@', '24').replace('--time=01:30:00', '--time=04:00:00')
                 .replace('2 model hours from 1 July 2024', '1 model day from 1 July 2024'))
    r = subprocess.run(['bash', '-n', str(s)], capture_output=True, text=True)
    n3.req(r.returncode == 0, r.stderr)
    jobs = {}
    for name in RUNS:
        r = subprocess.run(['sbatch', '--parsable', f'--job-name=ONEST_{name}', str(s), name], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'sbatch {name}: {r.stderr}')
        jobs[name] = r.stdout.strip().split(';')[0]
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', ' '.join(f'{k} {v}' for k, v in jobs.items()), '(each 1 model day on one Turin node, up to 4 h)')


def status():
    js = D / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    n3.sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%16,State,Elapsed,ExitCode,NodeList%16')
    for name, jid in j.items():
        rd = D / name / f'run_{jid}'
        print(f'\n===== {name} (job {jid})')
        if not rd.exists():
            print('not started'); continue
        n3.sh(f'cat {rd}/EVIDENCE/result.txt 2>/dev/null; grep -h -E "^check|CHECK" {D}/logs/ONEST_{name}_{jid}.out | cut -c1-900')
        n3.sh(f'grep -n -E "BLOW|VMAX|IMAX|NODE|IINT|ERROR|not found" {rd}/croco.out | head -12; head -c 400 {rd}/croco.err')
        n3.sh(f'grep -E "^ *[0-9]+ +[0-9]+\\.[0-9]+ +[0-9.E+-]+ +[0-9.E+-]+" {rd}/croco.out | tail -n 6', 6)
        try:
            speeds(rd, top=3)
        except Exception as e:  # a run that stopped early may leave an incomplete file
            print('speeds failed:', e)


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'speeds':
        for a in sys.argv[2:]:
            speeds(a)
    else:
        {'submit': submit, 'status': status}[cmd]()
PYEOF
if ! sha256sum ~/n3e_day.py | grep -q ^833072373bacaa6a; then echo 'STOP: the script did not copy cleanly. Upload step N3e again.'
else $PY -B ~/n3e_day.py submit 2>&1 | cut -c1-300; fi
