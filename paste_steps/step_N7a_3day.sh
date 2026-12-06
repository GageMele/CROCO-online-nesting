#!/bin/bash
# Step N7a: one 3-model-day run with the N6 visc setup (blendsm grids, UV_VIS2, D1 10 / D2 2 m2/s)
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n7_3day.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N7: three model days with the N6 setup that survived.

    PY -B n7_3day.py submit      login node: config and one 3-model-day run
    PY -B n7_3day.py check RUN   (end of the run) checks and the current summary (from n5_fix.py)
    PY -B n7_3day.py status      job state and the summary next to the 1-day N6 visc run

Setup = N6 visc: N5 blendsm grids, UV_VIS2 executable (4x24 layout, 96 ranks), lateral viscosity D0 0, D1 10, D2 2 m2/s,
time steps D0 60 s, D1 5 s, D2 1.67 s, from 1 July 2024. Changes: 3 model days instead of 1, history every 3 hours
(so record r is model hour 3 r), and a restart at the end so the run can be continued (if CROCO writes it). Question: do the D2 surface jets
(5,000-9,000 cells > 1.5 m/s during day 1) level off, or keep growing?
Everything is written under WORK/ONLINE_NEST_R1/n7_3day.
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

P = Path('/ibex/project/c2383/CROCO_SETUP')
HOME = P / 'WORK/ONLINE_NEST_R1'
N3 = HOME / 'n3_smoke'
N6 = HOME / 'n6_mix'
N7 = HOME / 'n7_3day'
PY = P / 'ENVS/croco_pyenv/bin/python'
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n5_fix as n5  # noqa: E402
import n6_mix as n6  # noqa: E402

DAYS = 3
HIS_H = 3


def configs():
    src, d = N6 / 'cfg' / 'visc', N7 / 'cfg' / 'visc3d'
    d.mkdir(parents=True, exist_ok=True)
    for f in ('AGRIF_FixedGrids.in', 'GRIDS', 'EXEFILE'):
        shutil.copyfile(src / f, d / f)
    n3.req(Path(Path((d / 'EXEFILE').read_text().strip()).read_text().strip()).exists(), 'UV_VIS2 executable missing')
    for k, sfx in ((0, ''), (1, '.1'), (2, '.2')):
        lines = (src / f'croco.in{sfx}').read_text().split('\n')
        i = next(i for i, x in enumerate(lines) if x.startswith('time_stepping:')) + 1
        nt, dt, nfast, ninfo = lines[i].split()
        per_h = int(nt) // 24
        n3.req(per_h * 24 == int(nt), f'D{k}: NTIMES {nt} is not one day of whole hours')
        old = n3.block(lines, 'time_stepping:', [f'{int(nt) * DAYS} {dt} {nfast} {ninfo}'])
        oh = n3.block(lines, 'history:', [f'T {per_h * HIS_H} 0'])
        j = next(i for i, x in enumerate(lines) if x.startswith('restart:')) + 1
        keep = lines[j].split()[1]
        orst = n3.block(lines, 'restart:', [f'{int(nt) * DAYS} {keep}'])
        (d / f'croco.in{sfx}').write_text('\n'.join(lines))
        vis = lines[next(i for i, x in enumerate(lines) if x.startswith('lateral_visc:')) + 1].strip()
        print(f'D{k}: time_stepping {old[0]} -> {int(nt) * DAYS} {dt} {nfast} {ninfo}; history {oh[0]} -> T {per_h * HIS_H} 0; '
              f'restart {orst[0]} -> {int(nt) * DAYS} {keep}; lateral_visc {vis}', flush=True)


def check(rd):
    n5.check(rd)


def submit():
    js = N7 / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    (N7 / 'logs').mkdir(parents=True, exist_ok=True)
    configs()
    me = HOME / 'n7_3day.py'
    shutil.copyfile(Path(__file__).resolve(), me)
    t = (n6.RUN.replace('@N6@', '@N7@').replace('--time=05:00:00', '--time=08:00:00')
         .replace('One N6 run: 1 model day', 'The N7 run: 3 model days'))
    t = (t.replace('@N7@', str(N7)).replace('@N3@', str(N3)).replace('@NB@', str(n3.nb32_run()))
         .replace('@MODULES@', MODULES).replace('@PY@', str(PY)).replace('@ME@', str(me)))
    n3.req('@' not in t, 'unreplaced placeholder in run.slurm')
    (N7 / 'run.slurm').write_text(t)
    r = subprocess.run(['bash', '-n', str(N7 / 'run.slurm')], capture_output=True, text=True)
    n3.req(r.returncode == 0, r.stderr)
    r = subprocess.run(['sbatch', '--parsable', '--job-name=ONEST_n7visc3d', str(N7 / 'run.slurm'), 'visc3d'],
                       capture_output=True, text=True)
    n3.req(r.returncode == 0, f'sbatch: {r.stderr}')
    jid = r.stdout.strip().split(';')[0]
    js.write_text(json.dumps({'visc3d': jid}))
    print(f'SUBMITTED visc3d {jid} (3 model days, about 3.2 h once started)')


def status():
    js = N7 / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    jid = json.loads(js.read_text())['visc3d']
    n3.sh(f'sacct -j {jid} -X -n -o JobID,JobName%18,State,Elapsed,ExitCode,NodeList%16')
    rd = N7 / 'runs' / 'visc3d' / jid
    if not (rd / 'EVIDENCE/result.txt').exists():
        print('no result yet' + (f'; last energy lines:' if (rd / 'croco.out').exists() else ' (waiting)'))
        if (rd / 'croco.out').exists():
            n3.sh(f'grep -E "^ *[0-9]+ +[0-9]+\\.[0-9]+ +[0-9.E+-]+ +[0-9.E+-]+" {rd}/croco.out | tail -n 3', 3)
        return
    n3.sh(f'cat {rd}/EVIDENCE/result.txt; grep -h -E "^check|CHECK" {N7}/logs/ONEST_n7visc3d_{jid}.out | cut -c1-600')
    n3.sh(f'grep -n -E "BLOW|VMAX|IMAX|NODE|IINT|ERROR" {rd}/croco.out | head -8', 8)
    print(f'(records are every {HIS_H} model hours: record r = hour {HIS_H} r)')
    n3.sh(f'sed -n "/--- hourly currents/,\\$p" {N7}/logs/ONEST_n7visc3d_{jid}.out', 40)
    n3.sh(f'ls -l {rd}/croco_rst.nc* 2>/dev/null')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'status': status}[cmd]()
PYEOF
echo "$(sha256sum ~/n7_3day.py | cut -c1-16) (expected 22474700a31a9399)"
cd ~ && $PY -B ~/n7_3day.py submit 2>&1 | cut -c1-400
