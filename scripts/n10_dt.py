#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N10: can D1 and D2 take longer time steps without changing the answer?

    PY -B n10_dt.py submit       login node: configs and job scripts only, then queues one build, five 3-day runs
                                 and a comparison job after them (all analysis runs in batch jobs)
    PY -B n10_dt.py check RUN    (end of each run) checks and the current summary (from n5_fix.py)
    PY -B n10_dt.py compare      (batch job, after all runs) each run against N8 "nudge", next to the noise run
    PY -B n10_dt.py status       login node, reads logs only: job states, timings and the comparison table

Reference: N8 "nudge" (job 57423111): blendsm grids, UV_VIS2 4x24 build, VISC2 0 / 10 / 2 m2/s, D2 nudging 2 h in /
1 day out, D0 60 s, D1 5 s, D2 1.67 s, 3 model days from 1 July 2024, history every 3 h. Every run below is identical
except for what is listed. Physics only: N9 showed the biology leaves the physics bit-identical and costs a fixed
factor, so the time-step answer carries over to NPZD.

  noise8x12      reference time steps, 8x12 layout (new UV_VIS2 build). Different layouts give chaotically different,
                 equally valid answers (N4), so this run measures how far two equally correct runs drift apart.
  d1dt10         D1 10 s (refinement 6), D2 1.67 s (refinement 6 in D1)
  d2dt25         D1 5 s, D2 2.5 s (refinement 2)
  d1dt10_d2dt2   D1 10 s, D2 2.0 s (refinement 5)
  d1dt10_d2dt25  D1 10 s, D2 2.5 s (refinement 4)

Pass rule, fixed before the runs: a faster setting is accepted only if
  (1) it runs 3 days with no blow-up and no growth of fast currents (no D1 or D2 cell > 1.5 m/s after hour 12);
  (2) on every grid, its rms difference from N8 at hours 24, 48 and 72 (surface temperature, surface speed, sea
      level) is no more than 1.5 times that of noise8x12, i.e. the time step changes the answer no more than the
      CPU layout already does;
  (3) its D2 vs D1 box-mean sea level stays within 1 cm rms, and box-mean surface temperatures stay within 0.05 C of N8.
Otherwise the reference time steps stay. Everything is written under WORK/ONLINE_NEST_R1/n10_dt.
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
N6 = HOME / 'n6_mix'
N8 = HOME / 'n8_nudge'
N10 = HOME / 'n10_dt'
PY = P / 'ENVS/croco_pyenv/bin/python'
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n5_fix as n5  # noqa: E402
import n6_mix as n6  # noqa: E402

DAYS, HIS_H = 3, 3
RUNS = {  # name: (D1 time refinement in D0, D2 time refinement in D1, layout)
    'noise8x12': (12, 3, '8x12'),
    'd1dt10': (6, 6, '4x24'),
    'd2dt25': (12, 2, '4x24'),
    'd1dt10_d2dt2': (6, 5, '4x24'),
    'd1dt10_d2dt25': (6, 4, '4x24'),
}
CHECK_HOURS = (24, 48, 72)

BUILD = n6.BUILD.replace('#SBATCH --job-name=ONEST_n6build', '#SBATCH --job-name=ONEST_n10build') \
    .replace('@N6@/logs', '@N10@/logs').replace('@N6@/build', '@N10@/build8x12') \
    .replace('The N4 4x24 build', 'The N4 8x12 build').replace('macro_diff_vs_4x24', 'macro_diff_vs_8x12') \
    .replace('against the 4x24 build', 'against the 8x12 build')

COMPARE = r'''#!/bin/bash
#SBATCH --job-name=ONEST_n10compare
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=@N10@/logs/%x_%j.out
#SBATCH --error=@N10@/logs/%x_%j.err
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
module purge
module load @MODULES@
"@PY@" -B @ME@ compare
'''


def n8_run():
    return N8 / 'runs/nudge' / json.loads((N8 / 'jobs.json').read_text())['nudge']


def configs():
    src = N8 / 'cfg' / 'nudge'
    log = []
    for name, (r1, r2, lay) in RUNS.items():
        d = N10 / 'cfg' / name
        d.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src / 'GRIDS', d / 'GRIDS')
        (d / 'EXEFILE').write_text(str(N10 / 'build8x12/EXE') if lay == '8x12' else (src / 'EXEFILE').read_text().strip())
        fx = (src / 'AGRIF_FixedGrids.in').read_text().split('\n')
        n3.req([x.strip() for x in (fx[0], fx[2], fx[4])] == ['1', '1', '0'], 'unexpected AGRIF_FixedGrids.in')
        fx[1] = fx[1].rsplit(None, 2)[0] + f'  {r1}  {r1}'
        fx[3] = fx[3].rsplit(None, 2)[0] + f'  {r2}  {r2}'
        (d / 'AGRIF_FixedGrids.in').write_text('\n'.join(fx[:5]) + f'\n# {name} (n10_dt.py)\n')
        per_min = {0: 1, 1: r1, 2: r1 * r2}
        dts = {0: 60.0, 1: 60.0 / r1, 2: 60.0 / (r1 * r2)}
        for k, sfx in ((0, ''), (1, '.1'), (2, '.2')):
            lines = (src / f'croco.in{sfx}').read_text().split('\n')
            i = next(i for i, x in enumerate(lines) if x.startswith('time_stepping:')) + 1
            nfast = lines[i].split()[2]
            nt = 1440 * DAYS * per_min[k]
            dt = f'{dts[k]:.14g}'
            o1 = n3.block(lines, 'time_stepping:', [f'{nt} {dt} {nfast} {60 * per_min[k]}'])
            n3.block(lines, 'history:', [f'T {60 * HIS_H * per_min[k]} 0'])
            j = next(i for i, x in enumerate(lines) if x.startswith('restart:')) + 1
            n3.block(lines, 'restart:', [f'{nt} {lines[j].split()[1]}'])
            (d / f'croco.in{sfx}').write_text('\n'.join(lines))
            log.append(f'{name:14s} D{k}: dt {o1[0].split()[1]} -> {dt} s, NTIMES {nt}, NDTFAST {nfast}')
        log.append(f'{name:14s} AGRIF_FixedGrids.in: {fx[1].strip()} / {fx[3].strip()}; layout {lay}')
    print('\n'.join(log), flush=True)


def check(rd):
    n5.check(rd)


# ---------------------------------------------------------------- comparison (batch job)
def fields(f, r, wet):
    from netCDF4 import Dataset
    with Dataset(f) as d:
        u = np.ma.filled(d['u'][r, -1], 0.); v = np.ma.filled(d['v'][r, -1], 0.)
        sp = np.zeros(wet.shape)
        sp[1:-1, 1:-1] = np.hypot(.5 * (u[1:-1, 1:] + u[1:-1, :-1]), .5 * (v[1:, 1:-1] + v[:-1, 1:-1]))
        return {'sst': np.ma.filled(d['temp'][r, -1], 0.), 'speed': sp, 'zeta': np.ma.filled(d['zeta'][r], 0.)}


def compare():
    j = json.loads((N10 / 'jobs.json').read_text())
    ref = n8_run()
    rows = {}
    for name in RUNS:
        rd = N10 / 'runs' / name / j[name]
        if not (rd / 'EVIDENCE/result.txt').exists() or 'status=0' not in (rd / 'EVIDENCE/result.txt').read_text():
            print(f'{name}: no complete run, skipped', flush=True); continue
        for k, sfx in ((0, ''), (1, '.1'), (2, '.2')):
            g = n3.grid(rd / 'CROCO_FILES' / f'croco_grd.nc{sfx}'); wet = g['mask_rho'] > 0
            for h in CHECK_HOURS:
                r = h // HIS_H
                a, b = fields(rd / f'croco_his.nc{sfx}', r, wet), fields(ref / f'croco_his.nc{sfx}', r, wet)
                rows[(name, k, h)] = {f: float(np.sqrt(np.mean((a[f] - b[f])[wet] ** 2))) for f in a}
                rows[(name, k, h)]['sst_mean_diff'] = float(a['sst'][wet].mean() - b['sst'][wet].mean())
    print('--- rms difference from N8 nudge (surface temperature C, surface speed m/s, sea level m); '
          'in brackets: ratio to noise8x12 (pass if <= 1.5); box-mean SST difference C (pass if |x| <= 0.05)')
    verdict = {}
    for name in RUNS:
        if name == 'noise8x12' or (name, 0, 24) not in rows:
            continue
        ok = True
        for k in (0, 1, 2):
            for h in CHECK_HOURS:
                x, nz = rows[(name, k, h)], rows.get(('noise8x12', k, h))
                # Ratio to layout noise. When both the run and the noise run are exactly identical to N8
                # (as on D0, which neither the child time step nor the layout changes), the ratio is 0/0;
                # an identical field is a pass, so it is reported as 0 rather than NaN. A nonzero
                # difference against zero noise stays NaN and fails, because NaN <= 1.5 is False.
                rat = {f: (x[f] / nz[f] if nz[f] > 0 else (0. if x[f] == 0 else float('nan'))) if nz else float('nan')
                       for f in ('sst', 'speed', 'zeta')}
                ok &= all(v <= 1.5 for v in rat.values()) and abs(x['sst_mean_diff']) <= 0.05
                print(f'{name:14s} D{k} h{h:2d}: SST {x["sst"]:.4f} ({rat["sst"]:.2f}), speed {x["speed"]:.4f} ({rat["speed"]:.2f}), '
                      f'zeta {x["zeta"]:.4f} ({rat["zeta"]:.2f}); box SST diff {x["sst_mean_diff"]:+.4f}', flush=True)
        verdict[name] = ok
    for k in (0, 1, 2):
        for h in CHECK_HOURS:
            x = rows.get(('noise8x12', k, h))
            if x:
                print(f'noise8x12      D{k} h{h:2d}: SST {x["sst"]:.4f}, speed {x["speed"]:.4f}, zeta {x["zeta"]:.4f}; '
                      f'box SST diff {x["sst_mean_diff"]:+.4f}', flush=True)
    for name in RUNS:
        rd = N10 / 'runs' / name / j[name]
        try:
            n3.req((rd / 'croco_his.nc.2').exists(), 'no D2 history')
            sys.stdout.flush()
            import n8_nudge as n8
            n8.zeta_vs_d1(rd)
        except Exception as e:
            print(f'{name}: sea-level comparison failed: {e!r}')
    print('VERDICT (rule part 2, accuracy vs layout noise): ' + json.dumps(verdict), flush=True)


# ---------------------------------------------------------------- queue
def submit():
    js = N10 / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    src8 = Path((N4 / 'builds/8x12/EXE').read_text().strip()).parent
    n3.req((src8 / 'SOURCE/OCEAN/jobcomp').exists() and (src8 / 'EVIDENCE/compiled_cpp_macros.txt').exists(), f'{src8} incomplete')
    n3.req((HOME / 'n8_nudge.py').exists(), 'n8_nudge.py missing in the work folder')
    for d in ('logs', 'build8x12'):
        (N10 / d).mkdir(parents=True, exist_ok=True)
    configs()
    me = HOME / 'n10_dt.py'
    shutil.copyfile(Path(__file__).resolve(), me)
    run = (n6.RUN.replace('@N6@', '@N10@').replace('--time=05:00:00', '--time=08:00:00')
           .replace('One N6 run: 1 model day', 'One N10 run: 3 model days'))

    def render(t):
        return (t.replace('@N10@', str(N10)).replace('@N3@', str(N3)).replace('@NB@', str(n3.nb32_run())).replace('@SRC@', str(src8))
                .replace('@MODULES@', MODULES).replace('@PY@', str(PY)).replace('@ME@', str(me)))
    for name, t in (('build.slurm', BUILD), ('run.slurm', run), ('compare.slurm', COMPARE)):
        (N10 / name).write_text(render(t))
        r = subprocess.run(['bash', '-n', str(N10 / name)], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'{name}: {r.stderr}')
        n3.req('@' not in (N10 / name).read_text(), f'{name}: unreplaced placeholder')

    def sb(*a):
        r = subprocess.run(['sbatch', '--parsable', *a], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'sbatch {a}: {r.stderr}')
        return r.stdout.strip().split(';')[0]
    jobs = {'build': sb(str(N10 / 'build.slurm'))}
    for name, (_, _, lay) in RUNS.items():
        dep = [f'--dependency=afterok:{jobs["build"]}'] if lay == '8x12' else []
        jobs[name] = sb(f'--job-name=ONEST_n10{name}', *dep, str(N10 / 'run.slurm'), name)
    jobs['compare'] = sb('--dependency=afterany:' + ':'.join(jobs[n] for n in RUNS), str(N10 / 'compare.slurm'))
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', ' '.join(f'{k} {v}' for k, v in jobs.items()), '(runs 3 model days each, 2-5 h once started; compare after all)')


def status():
    """Login node: reads logs and small text files only."""
    js = N10 / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    n3.sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%22,State,Elapsed,ExitCode,NodeList%16')
    n3.sh(f'grep -h -E "BUILD|compiled keys|^[<>]|exit_status" {N10}/logs/ONEST_n10build_{j["build"]}.out | cut -c1-200', 8)
    print('reference N8 nudge: ' + (n8_run() / 'EVIDENCE/result.txt').read_text().strip())
    for name in RUNS:
        rd = N10 / 'runs' / name / j[name]
        print(f'\n===== {name} (job {j[name]}); records every 3 model hours')
        if not (rd / 'EVIDENCE/result.txt').exists():
            print('no result yet'); continue
        n3.sh(f'cat {rd}/EVIDENCE/result.txt; grep -n -E "BLOW|VMAX|IINT" {rd}/croco.out | head -4', 6)
        n3.sh(f'sed -n "/--- hourly currents/,\\$p" {N10}/logs/ONEST_n10{name}_{j[name]}.out | sed -n "1,2p;14,27p"', 20)
    f = N10 / 'logs' / f'ONEST_n10compare_{j["compare"]}.out'
    print('\n===== comparison against N8')
    if f.exists():
        n3.sh(f'grep -v -E "^(Loading|  Load|Intel|Open MPI|You can|        module|UCX| +-+$| +Loading|  Loading| +NETCDF| *$)" {f} | cut -c1-400', 80)
    else:
        print('not run yet (it starts when all five runs have ended)')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'compare': compare, 'status': status}[cmd]()
