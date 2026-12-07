#!/bin/bash
# Step N8a: what CROCO did with the D2 boundary settings in N7, then two 3-day runs with the offline Fix A nudging on D2
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n8_nudge.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N8: the offline D2 boundary fix (Fix A) applied to the online D2.

    PY -B n8_nudge.py submit      login node: what CROCO did with the D2 boundary settings in N7, then two 3-day runs
    PY -B n8_nudge.py check RUN   (end of each run) checks and the current summary (from n5_fix.py)
    PY -B n8_nudge.py status      job states, summaries, and D2 vs D1 sea level (box mean) for N7 and both runs

N7 (3 days, viscosity D1 10 / D2 2 m2/s): no blow-up, D1 clean, but the D2 surface jets grew on day 2 to 40,000-53,000
cells > 1.5 m/s (surface p99 4.3 m/s). The offline D2 (repo croco-child-d2, July 2022) had the same jets in the same
place (west edge, 22.22-22.25 N): surface-intensified, not wind-driven, KPP layer often 0 m, D1 calm there. They were an
open-boundary artefact (Orlanski radiation with nudging of 1 / 360 days for tracers and 3 / 360 for momentum, which
barely holds a 10 x 16 km box to D1). Fix A removed them (max 0.55 m/s over a month): nudg_cof 2 h in / 1 day out for
tracers and momentum, plus no second tide. The online D2 uses the same OBC keys (AGRIF_OBC_M3ORLANSKI /
AGRIF_OBC_TORLANSKI) and the same nudg_cof 1 / 360 / 3 / 360.

Two 3-model-day runs, identical to N7 visc3d (blendsm grids, D0 60 s, D1 5 s, D2 1.67 s, 4x24, history every 3 h)
except:
  nudge         D2 nudg_cof 0.0833 1. 0.0833 1. (Fix A); viscosity as N7 (UV_VIS2 build, D1 10, D2 2 m2/s)
  nudge_novisc  the same nudging, no lateral viscosity (N3 keys, 4x24 build): is the viscosity still needed?
Everything is written under WORK/ONLINE_NEST_R1/n8_nudge.
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

P = Path('/ibex/project/c2383/CROCO_SETUP')
HOME = P / 'WORK/ONLINE_NEST_R1'
N3 = HOME / 'n3_smoke'
N4 = HOME / 'n4_bench'
N7 = HOME / 'n7_3day'
N8 = HOME / 'n8_nudge'
PY = P / 'ENVS/croco_pyenv/bin/python'
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n5_fix as n5  # noqa: E402
import n6_mix as n6  # noqa: E402

NUDGE = '0.0833   1.   0.0833   1.'
RUNS = {'nudge': True, 'nudge_novisc': False}  # name: keep the N7 viscosity?


def n7_run():
    return N7 / 'runs/visc3d' / json.loads((N7 / 'jobs.json').read_text())['visc3d']


def what_croco_did():
    rd = n7_run()
    print(f'===== N7 run {rd}: how CROCO read the boundary settings', flush=True)
    n3.sh(f'grep -i -E "nudg|tau[mt]_|unrecogn.*(nudg|sponge|obc|tide)|tide|tidal" {rd}/croco.out | sed "s/  */ /g" | sort | uniq -c | head -30', 30)
    exe = Path(Path((N7 / 'cfg/visc3d/EXEFILE').read_text().strip()).read_text().strip()).parent
    n3.sh(f'grep -E "TIDE|OBC|NUDG|CLIMAT|FRC_BRY|ZNUDG|M2NUDG|M3NUDG|TNUDG" {exe}/EVIDENCE/compiled_cpp_macros.txt', 40)
    n3.sh(f'grep -n -A2 "^nudg_cof" {rd}/croco.in.2', 4)


def configs():
    src = N7 / 'cfg' / 'visc3d'
    for name, visc in RUNS.items():
        d = N8 / 'cfg' / name
        d.mkdir(parents=True, exist_ok=True)
        for f in ('AGRIF_FixedGrids.in', 'GRIDS', 'EXEFILE'):
            shutil.copyfile(src / f, d / f)
        if not visc:
            (d / 'EXEFILE').write_text(str(N4 / 'builds/4x24/EXE'))
        for k, sfx in ((0, ''), (1, '.1'), (2, '.2')):
            lines = (src / f'croco.in{sfx}').read_text().split('\n')
            ch = []
            if k == 2:
                old = n3.block(lines, 'nudg_cof:', [NUDGE])
                ch.append(f'nudg_cof {old[0]} -> {NUDGE}')
            if not visc:
                old = n3.block(lines, 'lateral_visc:', ['0.   0.'])
                ch.append(f'lateral_visc {old[0]} -> 0. 0.')
            (d / f'croco.in{sfx}').write_text('\n'.join(lines))
            print(f'{name:13s} D{k}: ' + ('; '.join(ch) or 'as N7'), flush=True)
        print(f'{name:13s} executable: {Path((d / "EXEFILE").read_text().strip()).read_text().strip()}', flush=True)


def zeta_vs_d1(rd):
    """Per record: D2 box-mean sea level, D1 mean over the same box, difference; and the rms difference."""
    from netCDF4 import Dataset
    rd = Path(rd)
    g1, g2 = n3.grid(rd / 'CROCO_FILES/croco_grd.nc.1'), n3.grid(rd / 'CROCO_FILES/croco_grd.nc.2')
    box = ((g1['lon_rho'] >= g2['lon_rho'].min()) & (g1['lon_rho'] <= g2['lon_rho'].max()) &
           (g1['lat_rho'] >= g2['lat_rho'].min()) & (g1['lat_rho'] <= g2['lat_rho'].max()) & (g1['mask_rho'] > 0))
    w2 = g2['mask_rho'] > 0
    with Dataset(rd / 'croco_his.nc.1') as d1, Dataset(rd / 'croco_his.nc.2') as d2:
        n = min(d1.dimensions['time'].size, d2.dimensions['time'].size)
        a = np.array([np.ma.filled(d2['zeta'][r], 0.)[w2].mean() for r in range(n)])
        b = np.array([np.ma.filled(d1['zeta'][r], 0.)[box].mean() for r in range(n)])
    print(f'--- box-mean sea level, D2 vs D1 over the D2 box ({int(box.sum())} D1 cells), {rd.name}')
    print('record: ' + ' '.join(f'{r}:{x:+.3f}/{y:+.3f}' for r, (x, y) in enumerate(zip(a, b))))
    print(f'D2 min/max {a.min():+.3f}/{a.max():+.3f}, D1 min/max {b.min():+.3f}/{b.max():+.3f}, '
          f'rms difference {np.sqrt(np.mean((a - b) ** 2)):.4f} m, correlation {np.corrcoef(a, b)[0, 1]:.3f}', flush=True)


def check(rd):
    n5.check(rd)


def submit():
    js = N8 / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    (N8 / 'logs').mkdir(parents=True, exist_ok=True)
    what_croco_did()
    try:
        zeta_vs_d1(n7_run())
    except Exception as e:
        print('sea-level comparison failed:', repr(e))
    configs()
    me = HOME / 'n8_nudge.py'
    shutil.copyfile(Path(__file__).resolve(), me)
    t = (n6.RUN.replace('@N6@', '@N8@').replace('--time=05:00:00', '--time=08:00:00')
         .replace('One N6 run: 1 model day', 'One N8 run: 3 model days'))
    t = (t.replace('@N8@', str(N8)).replace('@N3@', str(N3)).replace('@NB@', str(n3.nb32_run()))
         .replace('@MODULES@', MODULES).replace('@PY@', str(PY)).replace('@ME@', str(me)))
    n3.req('@' not in t, 'unreplaced placeholder in run.slurm')
    (N8 / 'run.slurm').write_text(t)
    r = subprocess.run(['bash', '-n', str(N8 / 'run.slurm')], capture_output=True, text=True)
    n3.req(r.returncode == 0, r.stderr)
    jobs = {}
    for name in RUNS:
        r = subprocess.run(['sbatch', '--parsable', f'--job-name=ONEST_n8{name}', str(N8 / 'run.slurm'), name],
                           capture_output=True, text=True)
        n3.req(r.returncode == 0, f'sbatch {name}: {r.stderr}')
        jobs[name] = r.stdout.strip().split(';')[0]
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', ' '.join(f'{k} {v}' for k, v in jobs.items()), '(3 model days each, about 3 h once started)')


def status():
    js = N8 / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    n3.sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%20,State,Elapsed,ExitCode,NodeList%16')
    print('(records are every 3 model hours: record r = hour 3 r)')
    for name, jid in j.items():
        rd = N8 / 'runs' / name / jid
        print(f'\n===== {name} (job {jid})')
        if not (rd / 'EVIDENCE/result.txt').exists():
            print('no result yet')
            if (rd / 'croco.out').exists():
                n3.sh(f'grep -E "^ *[0-9]+ +[0-9]+\\.[0-9]+ +[0-9.E+-]+ +[0-9.E+-]+" {rd}/croco.out | tail -n 2', 2)
            continue
        n3.sh(f'cat {rd}/EVIDENCE/result.txt; grep -h -E "^check|CHECK" {N8}/logs/ONEST_n8{name}_{jid}.out | cut -c1-600')
        n3.sh(f'grep -n -E "BLOW|VMAX|IMAX|NODE|IINT|ERROR" {rd}/croco.out | head -8', 8)
        n3.sh(f'sed -n "/--- hourly currents/,\\$p" {N8}/logs/ONEST_n8{name}_{jid}.out', 30)
        try:
            zeta_vs_d1(rd)
        except Exception as e:
            print('sea-level comparison failed:', repr(e))


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'status': status}[cmd]()
PYEOF
echo "$(sha256sum ~/n8_nudge.py | cut -c1-16) (expected 7fbcd4af6e1bafa3)"
cd ~ && $PY -B ~/n8_nudge.py submit 2>&1 | cut -c1-600
