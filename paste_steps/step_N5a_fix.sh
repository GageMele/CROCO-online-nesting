#!/bin/bash
# Step N5a: edge-depth and slope diagnostics, then new child grids (inputs job) and four 1-model-day test runs
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n5_fix.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N5: the D1 north-edge jet and the D2 night-time surface jets.

    PY -B n5_fix.py submit       login node: edge-depth and slope diagnostics, then queue the inputs job and 4 runs
    PY -B n5_fix.py inputs       (job) variant grids and child initial files
    PY -B n5_fix.py check RUN    (end of each run) checks and the hourly current summary
    PY -B n5_fix.py status       job states, results, and the hourly summary of each run next to the N3e baseline

The N3e 1-day run (day_ref) had two problems:
  D1: a 2 m/s bottom jet that stays 1-5 cells inside D1's north edge (38.80 E 22.74 N), where D0's 1 km depths jump
      between 250 and 700 m while D1 goes smoothly from 290 to 620 m: D1's edge depths do not match D0's.
  D2: from hour 18 the surface currents grow (21,700 cells > 1.5 m/s by hour 24) while D1 at the same places stays
      under 0.7 m/s and the wind is weak; during hours 1-18 the fastest D2 cells were bottom jets on D2's west edge.

Four 1-model-day runs from 1 July 2024 (same start, forcing and time steps as day_ref: D0 60 s, D1 5 s, D2 1.67 s),
96 ranks in the 4x24 layout (N4's fastest), hourly history:
  sponge   grids unchanged; stronger edge sponges: D1 4000 m / 50 m2/s (N3: 2000 / 20), D2 1200 m / 20 (N3: 400 / 4)
  blend    D1 depths blended to D0's over the outer 20 cells, D2 depths blended to that D1 over its outer 20 cells
           (both smoothed back to rx0 <= 0.195 afterwards); N3 sponges
  blendsm  blend, plus D2 smoothed to rx0 <= 0.12 everywhere (gentler reef walls); N3 sponges
  all      blendsm with the stronger sponges
The land masks never change. Everything is written under WORK/ONLINE_NEST_R1/n5_fix.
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
INP = N3 / 'inputs'
DAY = N3 / 'day1'
N4 = HOME / 'n4_bench'
N5 = HOME / 'n5_fix'
PY = P / 'ENVS/croco_pyenv/bin/python'
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402

BLEND = 20          # cells over which a child's depths go from the parent's (edge) to its own
RX0 = 0.195         # smoothing target of the N2 grids
RX0_D2 = 0.12       # gentler D2 for blendsm / all
HMIN = 5.0
SPONGE_N3 = {1: '2000.   20.', 2: '400.   4.'}
SPONGE_HI = {1: '4000.   50.', 2: '1200.   20.'}
RUNS = {'sponge': (None, SPONGE_HI), 'blend': ('blend', SPONGE_N3), 'blendsm': ('blendsm', SPONGE_N3), 'all': ('blendsm', SPONGE_HI)}
LAYOUT = '4x24'


# ---------------------------------------------------------------- bathymetry tools
def sgrid(N=32, ths=7.0, thb=2.0, hc=200.0):
    sc = (np.arange(0, N + 1) - N) / N
    csrf = (1 - np.cosh(ths * sc)) / (np.cosh(ths) - 1)
    cs = (np.exp(thb * csrf) - 1) / (1 - np.exp(-thb))
    return sc, cs, {'Vtransform': 2, 'hc': hc}


def pairs(a, axis):
    return (a[:, :-1], a[:, 1:]) if axis == 1 else (a[:-1], a[1:])


def rx0(h, wet):
    out = np.zeros(h.shape)
    for ax in (0, 1):
        (a, b), (wa, wb) = pairs(h, ax), pairs(wet, ax)
        r = np.where(wa & wb, np.abs(a - b) / (a + b), 0.)
        for sl in pairs(out, ax):
            np.maximum(sl, r, out=sl)
    return out


def rx1(h, wet):
    sc, cs, s = sgrid()
    z = n3.zlev(h, np.zeros(h.shape), sc, cs, s)
    out = np.zeros(h.shape)
    for ax in (0, 1):
        a, b = (z[:, :, :-1], z[:, :, 1:]) if ax == 1 else (z[:, :-1], z[:, 1:])
        wa, wb = pairs(wet, ax)
        num = np.abs(a[1:] - b[1:] + a[:-1] - b[:-1]); den = np.abs(a[1:] + b[1:] - a[:-1] - b[:-1])
        r = np.where(wa & wb, (num / np.maximum(den, 1e-9)).max(0), 0.)
        for sl in pairs(out, ax):
            np.maximum(sl, r, out=sl)
    return out


def smooth(h, wet, target, it=20000):
    """Raise the shallower cell of every wet pair steeper than target (volume-increasing rx0 smoothing)."""
    h = h.copy()
    for n in range(it):
        bad_any = False
        for ax in (0, 1):
            a, b = pairs(h, ax); wa, wb = pairs(wet, ax)
            bad = wa & wb & (np.abs(a - b) / (a + b) > target + 1e-6)
            if bad.any():
                bad_any = True
                need = np.maximum(a, b) * (1 - target) / (1 + target)
                np.copyto(a, np.maximum(a, need), where=bad)
                a, b = pairs(h, ax)
                np.copyto(b, np.maximum(b, need), where=bad)
        if not bad_any:
            return h, n
    return h, it


def edge_dist(shape):
    M, L = shape
    j, i = np.mgrid[0:M, 0:L]
    return np.minimum(np.minimum(j, M - 1 - j), np.minimum(i, L - 1 - i))


def on_child(parent, child, field=None):
    return n3.hinterp(parent['h'] if field is None else field, parent['lon_rho'][0], parent['lat_rho'][:, 0], child['lon_rho'], child['lat_rho'])


def mismatch(name, hc, hp, wet):
    d = edge_dist(hc.shape); dh = np.abs(hc - hp)
    out = []
    for lo, hi in ((0, 2), (3, 10), (11, 20), (21, 10 ** 6)):
        sel = wet & (d >= lo) & (d <= hi)
        if not sel.any():
            continue
        out.append(f'cells {lo}-{hi if hi < 10 ** 6 else "inner"} from edge: max {dh[sel].max():6.0f} m, rms {np.sqrt((dh[sel] ** 2).mean()):5.0f} m')
    print(f'{name} |child h - parent h on the child grid|: ' + '; '.join(out), flush=True)


def blended(hc, hp, wet, target):
    w = np.clip(edge_dist(hc.shape) / BLEND, 0, 1)
    h = np.maximum(w * hc + (1 - w) * hp, HMIN)
    h2, n = smooth(h, wet, target)
    return h2, n


# ---------------------------------------------------------------- diagnostics on the login node
def hot_cells():
    """D2 cells with surface speed > 1.5 m/s in day_ref hours 19-24, and D1 cells > 1.5 m/s (any level) in hours 9-24."""
    from netCDF4 import Dataset
    j = json.loads((DAY / 'jobs.json').read_text())
    rd = DAY / 'day_ref' / f'run_{j["day_ref"]}'
    res = {}
    for sfx, recs, lev in (('.2', range(19, 25), -1), ('.1', range(9, 25), None)):
        with Dataset(rd / f'croco_his.nc{sfx}') as d:
            hot = None
            for r in recs:
                u = np.ma.filled(d['u'][r] if lev is None else d['u'][r, lev], 0.)
                v = np.ma.filled(d['v'][r] if lev is None else d['v'][r, lev], 0.)
                if lev is None:
                    u, v = np.abs(u).max(0), np.abs(v).max(0)
                sp = np.zeros((v.shape[0] + 1, u.shape[1] + 1))
                sp[1:-1, 1:-1] = np.hypot(.5 * (u[1:-1, 1:] + u[1:-1, :-1]), .5 * (v[1:, 1:-1] + v[:-1, 1:-1]))
                hot = sp > 1.5 if hot is None else hot | (sp > 1.5)
        res[sfx] = hot
    return res


def diag():
    g = {k: n3.grid(INP / 'CROCO_FILES' / f'croco_grd.nc{s}') for k, s in ((1, '.1'), (2, '.2'))}
    g[0] = n3.grid(n3.SET / 'croco_grd.nc')
    w1, w2 = g[1]['mask_rho'] > 0, g[2]['mask_rho'] > 0
    mismatch('D1 vs D0', g[1]['h'], on_child(g[0], g[1]), w1)
    mismatch('D2 vs D1', g[2]['h'], on_child(g[1], g[2]), w2)
    try:
        hot = hot_cells()
    except Exception as e:
        print('hot-cell read failed:', repr(e)); hot = {}
    for k, wet, sfx in ((1, w1, '.1'), (2, w2, '.2')):
        r0, r1 = rx0(g[k]['h'], wet), rx1(g[k]['h'], wet)
        line = f'D{k} slopes, all wet cells: rx0 max {r0[wet].max():.3f}, rx1 p50 / p99 / max {np.percentile(r1[wet], 50):.1f} / {np.percentile(r1[wet], 99):.1f} / {r1[wet].max():.1f}'
        if sfx in hot:
            hc = hot[sfx] & wet
            d = edge_dist(wet.shape)
            line += (f'; fast cells ({int(hc.sum())}, {int((hc & (d <= BLEND)).sum())} within {BLEND} of an edge): rx1 p50 / max '
                     f'{np.percentile(r1[hc], 50):.1f} / {r1[hc].max():.1f}, h p50 {np.percentile(g[k]["h"][hc], 50):.0f} m' if hc.any() else '; no fast cells')
        print(line, flush=True)


# ---------------------------------------------------------------- inputs job
def inputs():
    g0 = n3.grid(n3.SET / 'croco_grd.nc')
    run = n3.nb32_run()
    nrrec, rst = n3.initial_of((run / 'croco.in').read_text())
    from netCDF4 import Dataset
    rep = {}
    for var in ('blend', 'blendsm'):
        c = N5 / 'inputs' / var / 'CROCO_FILES'
        n3.req(not c.exists(), f'{c} exists')
        c.mkdir(parents=True)
        for s in ('.1', '.2'):
            shutil.copyfile(INP / 'CROCO_FILES' / f'croco_grd.nc{s}', c / f'croco_grd.nc{s}')
        g1 = n3.grid(c / 'croco_grd.nc.1'); w1 = g1['mask_rho'] > 0
        h1, n1 = blended(g1['h'], on_child(g0, g1), w1, RX0)
        with Dataset(c / 'croco_grd.nc.1', 'a') as d:
            d['h'][:] = h1; d.setncattr('online_nest_n5', f'h blended to D0 over the outer {BLEND} cells, smoothed to rx0 {RX0} ({n1} passes)')
        g1 = n3.grid(c / 'croco_grd.nc.1')
        g2 = n3.grid(c / 'croco_grd.nc.2'); w2 = g2['mask_rho'] > 0
        t2 = RX0 if var == 'blend' else RX0_D2
        h2, n2 = blended(g2['h'], on_child(g1, g2), w2, t2)
        with Dataset(c / 'croco_grd.nc.2', 'a') as d:
            d['h'][:] = h2; d.setncattr('online_nest_n5', f'h blended to D1 ({var}) over the outer {BLEND} cells, smoothed to rx0 {t2} ({n2} passes)')
        g2 = n3.grid(c / 'croco_grd.nc.2')
        old = {1: n3.grid(INP / 'CROCO_FILES/croco_grd.nc.1')['h'], 2: n3.grid(INP / 'CROCO_FILES/croco_grd.nc.2')['h']}
        for k, gk, wk in ((1, g1, w1), (2, g2, w2)):
            dh = gk['h'] - old[k]
            print(f'{var} D{k}: h change max +{dh[wk].max():.0f} / {dh[wk].min():.0f} m, mean |dh| {np.abs(dh[wk]).mean():.1f} m, '
                  f'cells changed > 1 m {int((np.abs(dh) > 1)[wk].sum())} of {int(wk.sum())}; rx0 max {rx0(gk["h"], wk)[wk].max():.3f}; '
                  f'rx1 p99 / max {np.percentile(rx1(gk["h"], wk)[wk], 99):.1f} / {rx1(gk["h"], wk)[wk].max():.1f}', flush=True)
        mismatch(f'{var} D1 vs D0', g1['h'], on_child(g0, g1), w1)
        mismatch(f'{var} D2 vs D1', g2['h'], on_child(g1, g2), w2)
        rep[var] = {'D1': n3.make_ini(rst, nrrec - 1, g0, g1, c / 'croco_ini.nc.1'),
                    'D2': n3.make_ini(rst, nrrec - 1, g0, g2, c / 'croco_ini.nc.2')}
    (N5 / 'inputs' / 'report.json').write_text(json.dumps(rep, indent=1))
    print('INPUTS_OK', flush=True)


# ---------------------------------------------------------------- run configs
def configs():
    src = DAY / 'day_ref'
    log = []
    for name, (var, sp) in RUNS.items():
        d = N5 / 'cfg' / name
        d.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src / 'AGRIF_FixedGrids.in', d / 'AGRIF_FixedGrids.in')
        shutil.copyfile(src / 'croco.in', d / 'croco.in')
        for k in (1, 2):
            lines = (src / f'croco.in.{k}').read_text().split('\n')
            old = n3.block(lines, 'sponge:', [sp[k]])
            (d / f'croco.in.{k}').write_text('\n'.join(lines))
            log.append(f'{name:8s} D{k} sponge {old[0]} -> {sp[k]}; grids {var or "N3 (unchanged)"}')
        (d / 'GRIDS').write_text(str(N5 / 'inputs' / var / 'CROCO_FILES') if var else '')
    print('\n'.join(log), flush=True)


INPUTS = r'''#!/bin/bash
#SBATCH --job-name=ONEST_n5inputs
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=@N5@/logs/%x_%j.out
#SBATCH --error=@N5@/logs/%x_%j.err
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
module purge
module load @MODULES@
"@PY@" -B @ME@ inputs
'''

RUN = r'''#!/bin/bash
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --constraint=cpu_amd_epyc_9655
#SBATCH --nodes=1
#SBATCH --ntasks=96
#SBATCH --cpus-per-task=1
#SBATCH --mem=160G
#SBATCH --time=05:00:00
#SBATCH --export=NONE
#SBATCH --output=@N5@/logs/%x_%j.out
#SBATCH --error=@N5@/logs/%x_%j.err
# One N5 run: 1 model day from 1 July 2024, 4x24 layout. Usage: sbatch run.slurm NAME
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 FORT_BUFFERED=false SLURM_EXPORT_ENV=ALL
NAME=$1
NB=@NB@
CFG=@N5@/cfg/$NAME
EXE=$(cat @N4@/builds/@LAYOUT@/EXE)
RUN=@N5@/runs/$NAME/$SLURM_JOB_ID
test ! -e $RUN
mkdir -p $RUN/CROCO_FILES $RUN/EVIDENCE
cp $CFG/croco.in* $CFG/AGRIF_FixedGrids.in $RUN/
for f in $NB/CROCO_FILES/*; do ln -s "$(readlink -f $f)" $RUN/CROCO_FILES/$(basename $f); done
for f in @N3@/inputs/CROCO_FILES/*; do ln -sf $f $RUN/CROCO_FILES/$(basename $f); done
G=$(cat $CFG/GRIDS)
if [ -n "$G" ]; then for f in $G/*; do ln -sf $f $RUN/CROCO_FILES/$(basename $f); done; fi
ls -l $RUN/CROCO_FILES > $RUN/EVIDENCE/croco_files.txt
test -e $NB/ERA5 && ln -s "$(readlink -f $NB/ERA5)" $RUN/ERA5
cp $EXE $RUN/croco_model
chmod 0555 $RUN/croco_model
module purge
module load @MODULES@
cd $RUN
ulimit -s unlimited
T0=$(date +%s.%N)
set +e
srun --mpi=pmi2 --ntasks=$SLURM_NTASKS --cpus-per-task=1 --cpu-bind=cores --distribution=block:cyclic --kill-on-bad-exit=1 \
     ./croco_model croco.in > croco.out 2> croco.err
ST=$?
set -e
T1=$(date +%s.%N)
grep -q 'MAIN: DONE' croco.out || ST=${ST/#0/99}
if grep -Eqi 'blow[[:space:]*_-]*up|segmentation fault|forrtl: severe|error termination' croco.out croco.err; then ST=98; fi
echo "name=$NAME job=$SLURM_JOB_ID status=$ST node=$SLURM_JOB_NODELIST $(awk -v a=$T0 -v b=$T1 'BEGIN{printf "wall_s=%.0f", b-a}')" | tee EVIDENCE/result.txt
"@PY@" -B @ME@ check $RUN || true
exit $ST
'''


# ---------------------------------------------------------------- after a run
def summary(rd):
    """Per hour: D1 and D2 fastest speed (any level), cells > 1.5 m/s, fastest within 20 cells of an edge, D2 surface p99."""
    from netCDF4 import Dataset
    rd = Path(rd)
    rows = {}
    for k, sfx in ((1, '.1'), (2, '.2')):
        f = rd / f'croco_his.nc{sfx}'
        if not f.exists():
            continue
        g = n3.grid(rd / 'CROCO_FILES' / f'croco_grd.nc{sfx}')
        wet = (g['mask_rho'] > 0)[1:-1, 1:-1]
        edge = edge_dist(g['h'].shape)[1:-1, 1:-1] <= BLEND
        with Dataset(f) as d:
            for r in range(d.dimensions['time'].size):
                u = np.ma.filled(d['u'][r], 0.); v = np.ma.filled(d['v'][r], 0.)
                s = np.hypot(.5 * (u[:, 1:-1, 1:] + u[:, 1:-1, :-1]), .5 * (v[:, 1:, 1:-1] + v[:, :-1, 1:-1]))
                sm = np.where(wet, s.max(0), 0.); ss = s[-1][wet]
                rows.setdefault(r, {})[k] = (sm.max(), int((sm > 1.5).sum()), sm[edge].max(), np.percentile(ss, 99))
    print(f'--- hourly currents in {rd}')
    print('hour | D1 max m/s, cells > 1.5, max within 20 of edge | D2 max, cells > 1.5, max within 20 of edge, surface p99')
    for r in sorted(rows):
        x = rows[r]
        a = '{:5.2f} {:6d} {:5.2f}'.format(*x[1][:3]) if 1 in x else ' ' * 18
        b = '{:5.2f} {:6d} {:5.2f} {:5.2f}'.format(*x[2]) if 2 in x else ''
        print(f'{r:4d} | {a} | {b}', flush=True)


def check(rd):
    rd = Path(rd)
    try:
        n3.check(rd)
    except Exception as e:
        print('check failed:', repr(e))
    try:
        summary(rd)
    except Exception as e:
        print('summary failed:', repr(e))


def submit():
    js = N5 / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    n3.req((N4 / 'builds' / LAYOUT / 'EXE').exists(), f'{LAYOUT} build missing')
    diag()
    configs()
    (N5 / 'logs').mkdir(parents=True, exist_ok=True)
    me = HOME / 'n5_fix.py'
    shutil.copyfile(Path(__file__).resolve(), me)

    def render(t):
        return (t.replace('@N5@', str(N5)).replace('@N4@', str(N4)).replace('@N3@', str(N3)).replace('@NB@', str(n3.nb32_run()))
                .replace('@MODULES@', MODULES).replace('@PY@', str(PY)).replace('@ME@', str(me)).replace('@LAYOUT@', LAYOUT))
    for name, t in (('inputs.slurm', INPUTS), ('run.slurm', RUN)):
        (N5 / name).write_text(render(t))
        r = subprocess.run(['bash', '-n', str(N5 / name)], capture_output=True, text=True)
        n3.req(r.returncode == 0, r.stderr)

    def sb(*a):
        r = subprocess.run(['sbatch', '--parsable', *a], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'sbatch {a}: {r.stderr}')
        return r.stdout.strip().split(';')[0]
    ji = sb(str(N5 / 'inputs.slurm'))
    jobs = {'inputs': ji}
    for name, (var, _) in RUNS.items():
        dep = [f'--dependency=afterok:{ji}'] if var else []
        jobs[name] = sb(f'--job-name=ONEST_n5{name}', *dep, str(N5 / 'run.slurm'), name)
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', ' '.join(f'{k} {v}' for k, v in jobs.items()), '(runs: 1 model day each, about 1.5 h once started)')


def status():
    js = N5 / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    n3.sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%18,State,Elapsed,ExitCode,NodeList%16')
    n3.sh(f'grep -h -E "h change|vs D0|vs D1|INPUTS_OK|STOP|Error" {N5}/logs/ONEST_n5inputs_{j["inputs"]}.out | cut -c1-400; '
          f'tail -n 3 {N5}/logs/ONEST_n5inputs_{j["inputs"]}.err', 20)
    jd = json.loads((DAY / 'jobs.json').read_text())
    print('\n===== baseline: N3e day_ref (N3 grids and sponges, 12x8 layout)')
    summary(DAY / 'day_ref' / f'run_{jd["day_ref"]}')
    for name in RUNS:
        jid = j[name]; rd = N5 / 'runs' / name / jid
        print(f'\n===== {name} (job {jid})')
        if not (rd / 'EVIDENCE/result.txt').exists():
            print('no result yet' + (' (running or waiting)' if not rd.exists() or not (rd / 'croco.out').exists() else ''))
            continue
        n3.sh(f'cat {rd}/EVIDENCE/result.txt; grep -h -E "^check|CHECK" {N5}/logs/ONEST_n5{name}_{jid}.out | cut -c1-600')
        n3.sh(f'grep -n -E "BLOW|VMAX|IMAX|NODE|IINT|ERROR" {rd}/croco.out | head -8', 8)
        n3.sh(f'sed -n "/--- hourly currents/,\\$p" {N5}/logs/ONEST_n5{name}_{jid}.out', 30)


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'inputs': inputs, 'status': status, 'diag': diag}[cmd]()
PYEOF
if ! sha256sum ~/n5_fix.py | grep -q ^7968be75444e4e32; then echo 'STOP: the script did not copy cleanly. Upload step N5a again.'
else $PY -B ~/n5_fix.py submit 2>&1 | cut -c1-400; fi
