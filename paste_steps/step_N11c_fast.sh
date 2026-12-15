#!/bin/bash
# Step N11c: (1) rerun the N11 comparison so parts 2-4 run although both runs had the same D1 fast cells;
#            (2) locate the D1 fast cells of days 27-30 and compare with the parent. One batch job, read-only analysis.
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python; W=$P/WORK/ONLINE_NEST_R1; L=$W/n11_month/logs
cat > ~/n11_month.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N11: one model month (July 2024) at D2 2.5 s next to D2 1.67 s.

    PY -B n11_month.py submit       login node: configs and job scripts only, then queues the two month runs and a
                                    comparison job after them (all analysis runs in batch jobs)
    PY -B n11_month.py check RUN    (end of each run, inside the run job) checks and the daily current table
    PY -B n11_month.py compare      (batch job, after both runs) dt25 against dt167, verdict by the rule below
    PY -B n11_month.py status       login node, reads logs and small text files only

Why: N10 adopted D2 2.5 s from a 3-day test, which is one short sample. Gage asked (13 Dec 2026) for the month-long
check to run both time steps side by side, so the choice rests on a full month before production.

Both runs are the N8 "nudge" setup (job 57423111) apart from the D2 time step and the run length: blendsm grids,
UV_VIS2 4x24 build on 96 ranks (one Turin node), VISC2 0 / 10 / 2 m2/s, D2 nudging 2 h in / 1 day out, D0 60 s,
D1 5 s, NDTFAST 30, start 1 July 2024 from the same D0 restart and the same forcing files as N8 (the forcing folder
is read from N8's own job script, so a newer nb32 run cannot slip in), 31 model days.

  dt167   D2 1.67 s (time refinement 3 in D1), the reference
  dt25    D2 2.5 s (time refinement 2 in D1), the adopted setting

Same layout and same D0 / D1 steps, and the nest is one-way, so D0 and D1 must come out bit-identical in the two runs;
only D2 can differ. History: D0 daily, D1 and D2 every 3 h (one file per grid), restart at the end of the month.

Pass rule, fixed before the runs. D2 2.5 s stays adopted only if
  (1) both runs finish 31 days with no blow-up and no D1 or D2 cell > 1.5 m/s after hour 12;
  (2) D0 and D1 are bit-identical between the two runs (a check that nothing but the D2 step changed);
  (3) the systematic D2 difference is small:
      (a) monthly-mean D2 maps of surface temperature, surface speed and sea level differ by no more than 1.5 times the
          largest D2 layout noise measured in N10 (noise8x12: SST 0.187 C, speed 0.079 m/s, sea level 0.0124 m rms);
      (b) the D2 box-mean surface temperature differs by no more than 0.05 C at every daily check and in the month mean;
      (c) the monthly-mean D2 box-mean temperature profile differs by no more than 0.05 C at every s-level;
  (4) in both runs D2 box-mean sea level follows D1 over the same box within 1 cm rms.
Instantaneous daily D2 differences are printed for information; over a month they also include chaotic drift, which is
not a time-step bias, so they are not part of the rule. If dt25 fails, production uses 1.67 s. Everything is written
under WORK/ONLINE_NEST_R1/n11_month.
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
N8 = HOME / 'n8_nudge'
N11 = HOME / 'n11_month'
PY = P / 'ENVS/croco_pyenv/bin/python'
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n5_fix as n5  # noqa: E402
import n6_mix as n6  # noqa: E402

DAYS = 31
R1 = 12                                 # D1 time refinement in D0 (5 s), the same in both runs
RUNS = {'dt167': 3, 'dt25': 2}          # name: D2 time refinement in D1
HIS_H = {0: 24, 1: 3, 2: 3}             # history interval per grid, hours; D1 and D2 equal so records line up
NOISE = {'sst': 0.187, 'speed': 0.079, 'zeta': 0.0124}   # largest D2 rms difference of N10 noise8x12 vs N8
WALL = '2-12:00:00'                     # 60 h: 31 days at up to 1.4 h per model day plus 25 %, and the check
WALL_H = 60


def n8_nb():
    """The forcing run folder N8 used, read from N8's rendered job script (same D0 restart and forcing as N8)."""
    line = [x for x in (N8 / 'run.slurm').read_text().splitlines() if x.startswith('NB=')]
    n3.req(len(line) == 1, 'cannot read NB= from n8_nudge/run.slurm')
    nb = Path(line[0][3:].strip())
    n3.req((nb / 'CROCO_FILES').is_dir(), f'{nb}/CROCO_FILES missing')
    return nb


def configs():
    """Copy N8's nudge config and change only the D2 time refinement, run length, history and restart intervals."""
    src = N8 / 'cfg' / 'nudge'
    log = []
    for name, r2 in RUNS.items():
        d = N11 / 'cfg' / name
        d.mkdir(parents=True, exist_ok=True)
        for f in ('GRIDS', 'EXEFILE'):
            shutil.copyfile(src / f, d / f)
        fx = (src / 'AGRIF_FixedGrids.in').read_text().split('\n')
        n3.req([x.strip() for x in (fx[0], fx[2], fx[4])] == ['1', '1', '0'], 'unexpected AGRIF_FixedGrids.in')
        n3.req(fx[1].split()[-2:] == [str(R1), str(R1)], f'N8 D1 refinement is not {R1}: {fx[1]}')
        fx[3] = fx[3].rsplit(None, 2)[0] + f'  {r2}  {r2}'
        (d / 'AGRIF_FixedGrids.in').write_text('\n'.join(fx[:5]) + f'\n# {name} (n11_month.py)\n')
        per_min = {0: 1, 1: R1, 2: R1 * r2}          # baroclinic steps per model minute on each grid
        dts = {k: 60.0 / v for k, v in per_min.items()}
        for k, sfx in ((0, ''), (1, '.1'), (2, '.2')):
            lines = (src / f'croco.in{sfx}').read_text().split('\n')
            i = next(i for i, x in enumerate(lines) if x.startswith('time_stepping:')) + 1
            nfast = lines[i].split()[2]
            nt = 1440 * DAYS * per_min[k]
            dt = f'{dts[k]:.14g}'
            if abs(float(lines[i].split()[1]) - dts[k]) < 1e-9:
                dt = lines[i].split()[1]                 # unchanged step: keep N8's exact text (1.66666666666667)
            o1 = n3.block(lines, 'time_stepping:', [f'{nt} {dt} {nfast} {60 * per_min[k]}'])
            n3.block(lines, 'history:', [f'T {60 * HIS_H[k] * per_min[k]} 0'])
            j = next(i for i, x in enumerate(lines) if x.startswith('restart:')) + 1
            n3.block(lines, 'restart:', [f'{nt} {lines[j].split()[1]}'])
            (d / f'croco.in{sfx}').write_text('\n'.join(lines))
            log.append(f'{name:6s} D{k}: dt {o1[0].split()[1]} -> {dt} s, NTIMES {nt}, NDTFAST {nfast}, history every {HIS_H[k]} h')
        log.append(f'{name:6s} AGRIF_FixedGrids.in: {fx[1].strip()} / {fx[3].strip()}')
    print('\n'.join(log), flush=True)


# ---------------------------------------------------------------- after a run (inside the run job)
def daily(rd):
    """Per model day, for D1 and D2: fastest current at any level, the most cells > 1.5 m/s in any record, and the
    D2 surface 99th percentile. Records are 3-hourly; the rule ignores the first 12 hours (adjustment from the start)."""
    from netCDF4 import Dataset
    rd = Path(rd)
    out = {}
    for k, sfx in ((1, '.1'), (2, '.2')):
        g = n3.grid(rd / 'CROCO_FILES' / f'croco_grd.nc{sfx}')
        wet = (g['mask_rho'] > 0)[1:-1, 1:-1]
        with Dataset(rd / f'croco_his.nc{sfx}') as d:
            for r in range(d.dimensions['time'].size):
                u = np.ma.filled(d['u'][r], 0.); v = np.ma.filled(d['v'][r], 0.)
                s = np.hypot(.5 * (u[:, 1:-1, 1:] + u[:, 1:-1, :-1]), .5 * (v[:, 1:, 1:-1] + v[:, :-1, 1:-1]))
                sm = np.where(wet, s.max(0), 0.)
                hour = r * HIS_H[k]
                # day index 0 holds hours 0-24 (the initial record and the record at exactly 24 h), 1 holds 27-48, ...
                o = out.setdefault((k, (hour - 1) // 24 if hour else 0), [0., 0, 0.])
                o[0] = max(o[0], float(sm.max()))
                if hour > 12:
                    o[1] = max(o[1], int((sm > 1.5).sum()))
                if k == 2:
                    o[2] = max(o[2], float(np.percentile(s[-1][wet], 99)))
    print(f'--- daily currents in {rd} (cells > 1.5 m/s counted after hour 12 only)')
    print('day | D1 max m/s, most cells > 1.5 | D2 max m/s, most cells > 1.5, surface p99')
    for day in sorted({d for _, d in out}):
        a, b = out.get((1, day), [np.nan, -1, 0]), out.get((2, day), [np.nan, -1, np.nan])
        print(f'{day + 1:3d} | {a[0]:5.2f} {a[1]:6d} | {b[0]:5.2f} {b[1]:6d} {b[2]:5.2f}', flush=True)
    worst = max([v[1] for v in out.values()] or [-1])
    print(f'FAST_CELLS_AFTER_12H={worst}', flush=True)


def check(rd):
    rd = Path(rd)
    for f in (n3.check, daily):
        try:
            f(rd)
        except Exception as e:
            print(f'{f.__name__} failed:', repr(e), flush=True)


# ---------------------------------------------------------------- comparison (batch job, after both runs)
def compare():
    from netCDF4 import Dataset
    j = json.loads((N11 / 'jobs.json').read_text())
    rd = {n: N11 / 'runs' / n / j[n] for n in RUNS}
    verdict = {}
    for n, d in rd.items():
        res = (d / 'EVIDENCE/result.txt')
        ok = res.exists() and 'status=0' in res.read_text()
        log = N11 / 'logs' / f'ONEST_n11{n}_{j[n]}.out'
        fast = [x for x in log.read_text(errors='replace').splitlines() if x.startswith('FAST_CELLS_AFTER_12H=')] if log.exists() else []
        verdict[f'1_{n}_finished_no_fast_cells'] = bool(ok and fast and fast[-1].split('=')[1] == '0')
        print(f'{n}: {res.read_text().strip() if res.exists() else "no result"}; {fast[-1] if fast else "no daily table"}', flush=True)
    # Only a run that did not finish stops the comparison. Fast cells (rule part 1) are reported in the verdict but the
    # remaining parts still run: in N11 both runs had the same D1 fast cells on days 27-30 (D1 does not depend on the
    # D2 step), so parts 2-4 are what separate the two D2 time steps.
    finished = {n: (d / 'EVIDENCE/result.txt').exists() and 'status=0' in (d / 'EVIDENCE/result.txt').read_text()
                for n, d in rd.items()}
    if not all(finished.values()):
        print('VERDICT ' + json.dumps(verdict) + ' -> a run did not finish; nothing more to compare', flush=True)
        return
    a, b = rd['dt25'], rd['dt167']

    # (2) D0 and D1 bit-identical: compare every stored record of every variable used below
    same = True
    for sfx in ('', '.1'):
        with Dataset(a / f'croco_his.nc{sfx}') as da, Dataset(b / f'croco_his.nc{sfx}') as db:
            n = min(da.dimensions['time'].size, db.dimensions['time'].size)
            for v in ('zeta', 'temp', 'u', 'v'):
                for r in range(n):
                    if not np.array_equal(np.ma.filled(da[v][r], 0.), np.ma.filled(db[v][r], 0.)):
                        same = False
                        print(f'D{0 if sfx == "" else 1} {v} record {r} differs', flush=True)
                        break
    verdict['2_D0_D1_bit_identical'] = same
    print(f'--- D0 and D1 bit-identical between dt25 and dt167: {same}', flush=True)

    # (3) D2: daily instantaneous differences (information), monthly means, box-mean SST and temperature profile
    g = n3.grid(a / 'CROCO_FILES/croco_grd.nc.2'); wet = g['mask_rho'] > 0
    with Dataset(a / 'croco_his.nc.2') as da, Dataset(b / 'croco_his.nc.2') as db:
        n = min(da.dimensions['time'].size, db.dimensions['time'].size)
        n3.req(n == DAYS * 24 // HIS_H[2] + 1, f'D2 has {n} records, expected {DAYS * 24 // HIS_H[2] + 1}')
        sums = {x: {f: np.zeros(wet.shape) for f in ('sst', 'speed', 'zeta')} for x in 'ab'}
        prof = {x: np.zeros(da.dimensions['s_rho'].size) for x in 'ab'}
        box_sst = {x: [] for x in 'ab'}
        print('--- D2 daily instantaneous rms difference dt25 - dt167 (information only; includes chaotic drift)')
        for r in range(1, n):                       # records 1..n-1: the month, excluding the shared initial state
            fa, fb = {}, {}
            for x, d, fx in (('a', da, fa), ('b', db, fb)):
                u = np.ma.filled(d['u'][r, -1], 0.); v = np.ma.filled(d['v'][r, -1], 0.)
                sp = np.zeros(wet.shape)
                sp[1:-1, 1:-1] = np.hypot(.5 * (u[1:-1, 1:] + u[1:-1, :-1]), .5 * (v[1:, 1:-1] + v[:-1, 1:-1]))
                t = np.ma.filled(d['temp'][r], 0.)
                fx.update(sst=t[-1], speed=sp, zeta=np.ma.filled(d['zeta'][r], 0.))
                for f in sums[x]:
                    sums[x][f] += fx[f]
                prof[x] += t[:, wet].mean(axis=1)
                box_sst[x].append(float(t[-1][wet].mean()))
            if (r * HIS_H[2]) % 24 == 0:
                rms = {f: float(np.sqrt(np.mean((fa[f] - fb[f])[wet] ** 2))) for f in fa}
                print(f'day {r * HIS_H[2] // 24:2d}: SST {rms["sst"]:.4f} C, speed {rms["speed"]:.4f} m/s, '
                      f'sea level {rms["zeta"]:.4f} m; box SST diff {box_sst["a"][-1] - box_sst["b"][-1]:+.4f} C', flush=True)
        m = n - 1
        mm = {f: float(np.sqrt(np.mean(((sums['a'][f] - sums['b'][f]) / m)[wet] ** 2))) for f in NOISE}
        verdict['3a_monthly_mean_maps'] = all(mm[f] <= 1.5 * NOISE[f] for f in NOISE)
        print('--- D2 monthly-mean map rms difference (limit 1.5x N10 noise): ' +
              ', '.join(f'{f} {mm[f]:.4f} (limit {1.5 * NOISE[f]:.4f})' for f in NOISE), flush=True)
        daily_idx = [i for i in range(m) if ((i + 1) * HIS_H[2]) % 24 == 0]
        dsst = np.array(box_sst['a']) - np.array(box_sst['b'])
        worst_day, mean_diff = float(np.abs(dsst[daily_idx]).max()), float(dsst.mean())
        verdict['3b_box_sst'] = worst_day <= 0.05 and abs(mean_diff) <= 0.05
        print(f'--- D2 box-mean SST difference: largest at a daily check {worst_day:.4f} C, month mean {mean_diff:+.4f} C (limit 0.05)')
        dp = (prof['a'] - prof['b']) / m
        verdict['3c_temperature_profile'] = float(np.abs(dp).max()) <= 0.05
        print('--- D2 monthly-mean box temperature by s-level (bottom to top), dt25 - dt167: ' +
              ' '.join(f'{x:+.3f}' for x in dp) + f'; largest {np.abs(dp).max():.4f} C (limit 0.05)', flush=True)

    # (4) D2 follows D1 in both runs
    import n8_nudge as n8
    import contextlib
    import io
    for name, d in rd.items():
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            n8.zeta_vs_d1(d)
        last = buf.getvalue().strip().splitlines()[-1]
        print(f'{name}: {last}', flush=True)
        verdict[f'4_{name}_zeta_vs_D1'] = float(last.split('rms difference ')[1].split()[0]) < 0.01
    verdict['time_step_parts_2_to_4'] = all(v for k, v in verdict.items() if not k.startswith('1_'))
    verdict['PASS_dt25'] = all(verdict.values())
    print('VERDICT ' + json.dumps(verdict), flush=True)


COMPARE = r'''#!/bin/bash
#SBATCH --job-name=ONEST_n11compare
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=@N11@/logs/%x_%j.out
#SBATCH --error=@N11@/logs/%x_%j.err
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
module purge
module load @MODULES@
"@PY@" -B @ME@ compare
'''


# ---------------------------------------------------------------- queue
def wall_limit_hours():
    """Largest time limit of the batch partition, from sinfo (days-hh:mm:ss or 'infinite')."""
    r = subprocess.run(['sinfo', '-h', '-p', 'batch', '-o', '%l'], capture_output=True, text=True)
    lim = sorted(set(r.stdout.split()))
    n3.req(lim, f'sinfo gave no time limit: {r.stderr}')
    best = 0.
    for x in lim:
        if x == 'infinite':
            return float('inf')
        dd, _, hms = x.rpartition('-')
        p = [int(y) for y in hms.split(':')]
        while len(p) < 3:
            p.insert(0, 0)
        best = max(best, 24 * int(dd or 0) + p[0] + p[1] / 60)
    return best


def submit():
    js = N11 / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    n3.req((HOME / 'n8_nudge.py').exists(), 'n8_nudge.py missing in the work folder')
    lim = wall_limit_hours()
    print(f'batch partition time limit {lim:.0f} h; each run asks for {WALL_H} h', flush=True)
    n3.req(lim >= WALL_H, 'the batch partition does not allow a month in one job; stop and ask')
    nb = n8_nb()
    print(f'forcing and D0 restart folder (from N8): {nb}', flush=True)
    (N11 / 'logs').mkdir(parents=True, exist_ok=True)
    configs()
    me = HOME / 'n11_month.py'
    shutil.copyfile(Path(__file__).resolve(), me)
    run = (n6.RUN.replace('@N6@', '@N11@').replace('--time=05:00:00', f'--time={WALL}')
           .replace('One N6 run: 1 model day', 'One N11 run: 31 model days'))
    n3.req(f'--time={WALL}' in run and 'NB=@NB@' in run, 'run template changed')

    def render(t):
        return (t.replace('@N11@', str(N11)).replace('@N3@', str(N3)).replace('@NB@', str(nb))
                .replace('@MODULES@', MODULES).replace('@PY@', str(PY)).replace('@ME@', str(me)))
    for name, t in (('run.slurm', run), ('compare.slurm', COMPARE)):
        (N11 / name).write_text(render(t))
        r = subprocess.run(['bash', '-n', str(N11 / name)], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'{name}: {r.stderr}')
        n3.req('@' not in (N11 / name).read_text(), f'{name}: unreplaced placeholder')

    def sb(*a):
        r = subprocess.run(['sbatch', '--parsable', *a], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'sbatch {a}: {r.stderr}')
        return r.stdout.strip().split(';')[0]
    jobs = {name: sb(f'--job-name=ONEST_n11{name}', str(N11 / 'run.slurm'), name) for name in RUNS}
    jobs['compare'] = sb('--dependency=afterany:' + ':'.join(jobs[n] for n in RUNS), str(N11 / 'compare.slurm'))
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', ' '.join(f'{k} {v}' for k, v in jobs.items()),
          '(each run is 31 model days, about 1-2 days of wall time once started; compare after both)')


def status():
    """Login node: reads logs and small text files only."""
    js = N11 / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    n3.sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%22,State,Elapsed,ExitCode,NodeList%16')
    for name in RUNS:
        rd = N11 / 'runs' / name / j[name]
        print(f'\n===== {name} (job {j[name]})')
        if (rd / 'EVIDENCE/result.txt').exists():
            n3.sh(f'cat {rd}/EVIDENCE/result.txt; grep -n -E "BLOW|VMAX|IINT" {rd}/croco.out | head -4', 6)
            n3.sh(f'sed -n "/--- daily currents/,\\$p" {N11}/logs/ONEST_n11{name}_{j[name]}.out', 40)
        elif (rd / 'croco.out').exists():
            # progress while running: the last D0 step line gives the model time reached
            n3.sh(f'grep -E "^ +[0-9]+ +[0-9.]+ " {rd}/croco.out | tail -1', 2)
        else:
            print('not started')
    f = N11 / 'logs' / f'ONEST_n11compare_{j["compare"]}.out'
    print('\n===== comparison dt25 vs dt167')
    if f.exists():
        n3.sh(f'grep -E "^(dt|D0|D2|day|---|VERDICT)" {f} | cut -c1-500', 60)
    else:
        print('not run yet (it starts when both runs have ended)')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'compare': compare, 'status': status}[cmd]()
PYEOF
cat > ~/n11c_d1fast.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting step N11c: where and why D1 has currents > 1.5 m/s on days 27-30 of the July 2024 month runs.

    PY -B n11c_d1fast.py            (batch job; reads the N11 dt25 run and the standalone D0 run, writes nothing)

Both N11 runs show the same D1 fast cells (D1 does not depend on the D2 step), up to 2.09 m/s and 2457 cells. Before
deciding anything we need to know whether this is an edge / sponge artefact like the N5 D1 north-edge jet, a
numerical problem in the interior, or a real event that the parent also shows. For days 25-31 this prints, per
3-hourly D1 record with fast cells: how many, how many within 20 cells of an open edge (the blended zone), the
nearest edge, the s-levels and depths, the position of the fastest cell; then the parent D0 speed at the same place
and time from the standalone D0 run that drives the nest; and the daily wind stress over D1 for the whole month.
"""
import sys
from pathlib import Path

import numpy as np

HOME = Path('/ibex/project/c2383/CROCO_SETUP/WORK/ONLINE_NEST_R1')
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n5_fix as n5  # noqa: E402
import n11_month as m  # noqa: E402

FAST = 1.5
FIRST_DAY, LAST_DAY = 25, 31


def tvar(d):
    """Model time in days from a CROCO history file (seconds in 'time' or 'scrum_time')."""
    for k in ('time', 'scrum_time', 'ocean_time'):
        if k in d.variables:
            return np.asarray(d[k][:], 'f8') / 86400.
    raise KeyError('no time variable')


def speed3d(d, r):
    """Speed at rho points (interior), all levels: shape (N, M-2, L-2)."""
    u = np.ma.filled(d['u'][r], 0.); v = np.ma.filled(d['v'][r], 0.)
    return np.hypot(.5 * (u[:, 1:-1, 1:] + u[:, 1:-1, :-1]), .5 * (v[:, 1:, 1:-1] + v[:, :-1, 1:-1]))


def main():
    from netCDF4 import Dataset
    import json
    j = json.loads((m.N11 / 'jobs.json').read_text())
    rd = m.N11 / 'runs/dt25' / j['dt25']
    g = n3.grid(rd / 'CROCO_FILES/croco_grd.nc.1')
    M, L = g['h'].shape
    wet = (g['mask_rho'] > 0)[1:-1, 1:-1]
    lon, lat, h = (g[k][1:-1, 1:-1] for k in ('lon_rho', 'lat_rho', 'h'))
    jj, ii = np.mgrid[1:M - 1, 1:L - 1]
    edge = n5.edge_dist((M, L))[1:-1, 1:-1]
    side = np.select([jj == np.minimum.reduce([jj, M - 1 - jj, ii, L - 1 - ii]),
                      M - 1 - jj == np.minimum.reduce([jj, M - 1 - jj, ii, L - 1 - ii]),
                      ii == np.minimum.reduce([jj, M - 1 - jj, ii, L - 1 - ii])], ['south', 'north', 'west'], 'east')
    print(f'D1 grid {M}x{L}, lon {lon.min():.3f}-{lon.max():.3f}, lat {lat.min():.3f}-{lat.max():.3f}; '
          f'edge zone = within {n5.BLEND} cells of an open edge', flush=True)

    # parent: the standalone D0 run whose files drive the nest (same folder N8 and N11 use)
    nb = m.n8_nb()
    d0f = sorted(f for f in nb.glob('croco_his*.nc') if not f.name.endswith(('.1', '.2')))
    print(f'standalone D0 history files in {nb}: {[f.name for f in d0f]}', flush=True)
    d0 = None
    if d0f:
        g0 = n3.grid(nb / 'CROCO_FILES/croco_grd.nc') if (nb / 'CROCO_FILES/croco_grd.nc').exists() else None
        d0 = (Dataset(d0f[0]), g0)

    with Dataset(rd / 'croco_his.nc.1') as d:
        t = tvar(d)
        t0 = t[0]
        hc = None
        recs = [r for r in range(len(t)) if FIRST_DAY - 1 < t[r] - t0 <= LAST_DAY]
        print(f'\n--- D1 records with currents > {FAST} m/s, model days {FIRST_DAY}-{LAST_DAY} (day 1 = 1 July)')
        print('day.hh | cells, in edge zone, nearest edge (cells) and side | s-levels (0 = bottom) min-max, '
              'depth m min-max | fastest: m/s, lon, lat, edge dist, s-level, depth, surface speed there | D0 there')
        allfast = []
        for r in recs:
            s = speed3d(d, r)
            s = np.where(wet[None], s, 0.)
            f = s > FAST
            if not f.any():
                continue
            k, y, x = np.nonzero(f)
            kk, yy, xx = np.unravel_index(np.argmax(s), s.shape)
            ne = edge[y, x]
            sides = {sd: int((side[y, x][ne <= n5.BLEND] == sd).sum()) for sd in ('south', 'north', 'west', 'east')}
            day = t[r] - t0
            par = ''
            if d0 and d0[1] is not None:
                ds, g0 = d0
                td = tvar(ds)                        # absolute model days (days since 2000-01-01, as in the nest)
                rr = int(np.argmin(np.abs(td - t[r])))
                if abs(td[rr] - t[r]) <= 0.13:
                    s0 = speed3d(ds, rr)
                    l0, a0 = g0['lon_rho'][1:-1, 1:-1], g0['lat_rho'][1:-1, 1:-1]
                    near = np.unravel_index(np.argmin((l0 - lon[yy, xx]) ** 2 + (a0 - lat[yy, xx]) ** 2), l0.shape)
                    inbox = (l0 >= lon.min()) & (l0 <= lon.max()) & (a0 >= lat.min()) & (a0 <= lat.max())
                    par = f'{s0[:, near[0], near[1]].max():.2f} at the point, D0 max over D1 box {s0.max(0)[inbox].max():.2f}'
                else:
                    par = 'no D0 record within 3 h'
            allfast.append((day, int(f.sum()), int((ne <= n5.BLEND).sum())))
            print(f'{int(day) + 1:2d}.{int(round((day % 1) * 24)):02d} | {f.sum():5d} {int((ne <= n5.BLEND).sum()):5d} {ne.min():3d} '
                  f'{max(sides, key=sides.get) if (ne <= n5.BLEND).any() else "-":5s} | {k.min():2d}-{k.max():2d} '
                  f'{h[y, x].min():6.0f}-{h[y, x].max():6.0f} | {s.max():.2f} {lon[yy, xx]:.3f} {lat[yy, xx]:.3f} '
                  f'{edge[yy, xx]:3d} {kk:2d} {h[yy, xx]:6.0f} {s[-1, yy, xx]:.2f} | {par}', flush=True)
            if hc is None or s.max() > hc[0]:
                hc = (s.max(), r, kk, yy, xx)
        if allfast:
            tot, ez = sum(a[1] for a in allfast), sum(a[2] for a in allfast)
            print(f'TOTAL fast-cell records {len(allfast)}, cell-records {tot}, in the edge zone {ez} ({100 * ez / tot:.0f}%)')
            # the column at the strongest point, to see whether it is a surface jet, a bottom jet or full depth
            _, r, kk, yy, xx = hc
            s = speed3d(d, r)
            print(f'column at the fastest point (record {r}): speed bottom->top ' +
                  ' '.join(f'{v:.2f}' for v in s[:, yy, xx]))

        # wind stress over D1, daily mean and max of the box mean, whole month (to see if days 27-30 are a wind event)
        print('\n--- D1 box-mean wind stress by day (N/m2): mean, max of the 3-hourly values')
        if 'sustr' in d.variables and 'svstr' in d.variables:
            for day in range(1, m.DAYS + 1):
                rs = [r for r in range(len(t)) if day - 1 < t[r] - t0 <= day]
                w = [float(np.hypot(.5 * (np.ma.filled(d['sustr'][r], 0.)[1:-1, 1:] + np.ma.filled(d['sustr'][r], 0.)[1:-1, :-1]),
                                    .5 * (np.ma.filled(d['svstr'][r], 0.)[1:, 1:-1] + np.ma.filled(d['svstr'][r], 0.)[:-1, 1:-1]))[wet].mean())
                     for r in rs]
                print(f'day {day:2d}: {np.mean(w):.4f} {np.max(w):.4f}', flush=True)
        else:
            print('no sustr/svstr in the D1 history; 2D variables present: ' +
                  ' '.join(k for k, v in d.variables.items() if v.ndim == 3))
    if d0:
        d0[0].close()


if __name__ == '__main__':
    main()
PYEOF
echo "$(sha256sum ~/n11_month.py | cut -c1-16) (expected 80e446030e333076)"
echo "$(sha256sum ~/n11c_d1fast.py | cut -c1-16) (expected 4ccb54e860c3c779)"
cp ~/n11_month.py ~/n11c_d1fast.py $W/
J=$(sbatch --parsable --job-name=ONEST_n11c --account=pi-foxmd --partition=batch --ntasks=1 --cpus-per-task=1 --mem=64G --time=04:00:00 \
    --output=$L/ONEST_n11c_%j.out --wrap="module purge; module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22; $PY -B $W/n11_month.py compare; echo; echo ===== D1 fast cells; $PY -B $W/n11c_d1fast.py")
echo "SUBMITTED n11c $J (about 30-60 min once started). Read the result with:"
echo "grep -v -E \"^ *(Loading|module|NETCDF|-+\$|\$)\" $L/ONEST_n11c_$J.out | cut -c1-500"
