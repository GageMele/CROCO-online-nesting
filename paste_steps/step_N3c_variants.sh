#!/bin/bash
# Step N3c: D2 depths around the blow-up cell, then three 2-hour variants of the smoke run (same executable, ~3 nodes in parallel)
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n3c_variants.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N3c: why D2 blew up, and three 2-hour variants of the smoke run.

    PY -B n3c_variants.py submit    login node: D2 depths and mask around the blow-up cell, then queue the variants
    PY -B n3c_variants.py check RUN (end of each run job) sanity of the history files
    PY -B n3c_variants.py status    job states, results, energy lines before any blow-up

The first smoke run (job 56845973) blew up in D2 after about 51 model minutes (D2 step 1234, STEP2D, 107 m/s at
D2 cell i 71, j ~33, about 38.920 E 22.199 N). The offline D2 runs stably at dt 2 s, NDTFAST 30 (barotropic step
0.067 s); online D2 had dt 2.5 s (0.083 s). The variants use the same executable and inputs as the smoke run
(the number of grids and the time refinement are read from AGRIF_FixedGrids.in at run time):

  d2dt167   D2 time refinement 3: dt 1.667 s, NDTFAST 30 (barotropic 0.056 s)   - the plan's safe option
  d2fast45  D2 dt 2.5 s as before, NDTFAST 45 (barotropic 0.056 s)              - is it only the barotropic step?
  d0d1      D0 > D1 only                                                       - D1 alone stable? cost of D0 + D1

More frequent energy lines (each grid every model minute) and 15-minute history on every grid.
Everything is written under WORK/ONLINE_NEST_R1/n3_smoke/variants.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

P = Path('/ibex/project/c2383/CROCO_SETUP')
HOME = P / 'WORK/ONLINE_NEST_R1'
N3 = HOME / 'n3_smoke'
INP = N3 / 'inputs'
V = N3 / 'variants'
PY = P / 'ENVS/croco_pyenv/bin/python'
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
HOURS = 2
BLOW = (33, 71)  # D2 (j, i) of the blow-up, as numpy indices of the rho arrays
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402  (the installed N3 script: block(), grid(), req(), sh())

VARIANTS = {  # name: (D2 time refinement or None for D0 > D1 only, D2 dt, D2 NDTFAST)
    'd2dt167': (3, '1.66666666666667', 30),
    'd2fast45': (2, '2.5', 45),
    'd0d1': (None, None, None),
}


def configs(name):
    tref, dt2, nf2 = VARIANTS[name]
    d = V / name
    d.mkdir(parents=True, exist_ok=True)
    log = []
    src = (INP / 'AGRIF_FixedGrids.in').read_text().split('\n')  # 1 / D1 line / 1 / D2 line / 0 / comments
    n3.req([x.strip() for x in (src[0], src[2], src[4])] == ['1', '1', '0'] and len(src[3].split()) == 8, 'unexpected AGRIF_FixedGrids.in')
    if tref:
        fx = src[:3] + [src[3].rsplit(None, 2)[0] + f'  {tref}  {tref}', '    0']
    else:
        fx = src[:2] + ['    0']
    fx = '\n'.join(fx) + f'\n# variant {name} of the N3 smoke run (n3c_variants.py)\n'
    (d / 'AGRIF_FixedGrids.in').write_text(fx)
    for lev, sfx in ((0, ''), (1, '.1'), (2, '.2')):
        if lev == 2 and not tref:
            continue
        lines = (INP / f'croco.in{sfx}').read_text().split('\n')
        steps_per_min = {0: 1, 1: 12, 2: 12 * (tref or 1)}[lev]
        dt = {0: '60', 1: '5', 2: dt2}[lev]
        nf = {0: 30, 1: 30, 2: nf2}[lev]
        new = [('time_stepping:', [f'{HOURS * 60 * steps_per_min} {dt} {nf} {steps_per_min}']),
               ('history:', [f'T {15 * steps_per_min} 0', f'croco_his.nc{sfx}'])]
        for h, nw in new:
            old = n3.block(lines, h, nw)
            log.append(f'{name} D{lev} {h:15s} {" | ".join(old)} -> {" | ".join(nw)}')
        (d / f'croco.in{sfx}').write_text('\n'.join(lines))
    log.append(f'{name} AGRIF_FixedGrids.in: ' + ' / '.join(x.strip() for x in fx.splitlines()[:4]))
    return log


def diag():
    """D2 depth, mask and smoothing around the blow-up cell, and D1 there."""
    from netCDF4 import Dataset
    f2 = INP / 'CROCO_FILES/croco_grd.nc.2'
    with Dataset(f2) as d:
        h = np.asarray(d['h'][:]); m = np.asarray(d['mask_rho'][:])
        hr = np.asarray(d['hraw'][0] if d['hraw'].ndim == 3 else d['hraw'][:]) if 'hraw' in d.variables else None
        lon, lat = np.asarray(d['lon_rho'][:]), np.asarray(d['lat_rho'][:])
    j0, i0 = BLOW
    print(f'D2 cell (j {j0}, i {i0}) at {lon[j0, i0]:.4f} E {lat[j0, i0]:.4f} N: h {h[j0, i0]:.1f} m, mask {m[j0, i0]:.0f}')
    sl = (slice(j0 - 6, j0 + 7), slice(i0 - 6, i0 + 7))
    print('D2 h (m), rows j', j0 + 6, 'down to', j0 - 6, ', columns i', i0 - 6, 'to', i0 + 6, '(mask 0 shown as ##):')
    for jj in range(j0 + 6, j0 - 7, -1):
        print(f'  j{jj:4d} ' + ' '.join('  ##' if m[jj, ii] == 0 else f'{h[jj, ii]:4.0f}' for ii in range(i0 - 6, i0 + 7)))
    if hr is not None:
        print('D2 hraw (m, survey before smoothing; negative = above sea level), same window:')
        for jj in range(j0 + 6, j0 - 7, -1):
            print(f'  j{jj:4d} ' + ' '.join(f'{hr[jj, ii]:4.0f}' for ii in range(i0 - 6, i0 + 7)))
    hh = h[sl]
    a = np.abs(np.diff(hh, axis=1)) / (hh[:, 1:] + hh[:, :-1]); b = np.abs(np.diff(hh, axis=0)) / (hh[1:] + hh[:-1])
    print(f'window rx0 max {max(a.max(), b.max()):.3f}; whole D2: cells at h <= 5.01 m {int(((h <= 5.01) & (m > 0)).sum())}, '
          f'min h {h[m > 0].min():.2f}', flush=True)
    d1 = n3.grid(INP / 'CROCO_FILES/croco_grd.nc.1')
    jj = int(np.argmin(np.abs(d1['lat_rho'][:, 0] - lat[j0, i0]))); ii = int(np.argmin(np.abs(d1['lon_rho'][0] - lon[j0, i0])))
    print(f'D1 at the same place (j {jj}, i {ii}): h {d1["h"][jj, ii]:.1f} m, mask {d1["mask_rho"][jj, ii]:.0f}; D1 3x3 h: '
          + str(np.round(d1['h'][jj - 1:jj + 2, ii - 1:ii + 2]).astype(int).tolist()), flush=True)
    with Dataset(INP / 'CROCO_FILES/croco_ini.nc.2') as d:
        u = np.asarray(d['u'][0, :, j0, i0 - 1:i0 + 1]); t = np.asarray(d['temp'][0, :, j0, i0])
        print(f'D2 initial at the cell: temp bottom..top {t[0]:.2f}..{t[-1]:.2f} C, u bottom..top {u[0].round(3).tolist()}..{u[-1].round(3).tolist()} m/s')


def check(run_dir):
    """Same checks as N3, for the grids that ran."""
    import contextlib
    import io
    run_dir = Path(run_dir)
    with contextlib.redirect_stdout(io.StringIO()) as buf:
        n3.check(run_dir)
    print('\n'.join(x for x in buf.getvalue().splitlines() if x.startswith('check ')), flush=True)
    res = json.loads((run_dir / 'check.json').read_text())
    ran = {k: r for k, r in res.items() if isinstance(r, dict)}
    ok = len(ran) >= 2 and all(r['nan'] == 0 and max(r['max_abs_u_v']) < 3 for r in ran.values())
    print(f'CHECK_{"OK" if ok else "PROBLEM"} for the grids that ran: {sorted(ran)}', flush=True)


RUN = r'''#!/bin/bash
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --constraint=cpu_amd_epyc_9655
#SBATCH --nodes=1
#SBATCH --ntasks=96
#SBATCH --cpus-per-task=1
#SBATCH --mem=160G
#SBATCH --time=01:30:00
#SBATCH --export=NONE
#SBATCH --output=@V@/logs/%x_%j.out
#SBATCH --error=@V@/logs/%x_%j.err
# One N3c variant: 2 model hours from 1 July 2024, 96 ranks (12 x 8) on one Turin node. Usage: sbatch run_variant.slurm NAME
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 FORT_BUFFERED=false SLURM_EXPORT_ENV=ALL
NAME=$1
NB=@NB@
INP=@N3@/inputs
CFG=@V@/$NAME
EXE=$(cat @N3@/BUILD_EXE)
RUN=$CFG/run_$SLURM_JOB_ID
test ! -e $RUN
mkdir -p $RUN/CROCO_FILES $RUN/EVIDENCE
cp $CFG/croco.in* $CFG/AGRIF_FixedGrids.in $RUN/
for f in $NB/CROCO_FILES/*; do ln -s "$(readlink -f $f)" $RUN/CROCO_FILES/$(basename $f); done
for f in $INP/CROCO_FILES/*; do ln -s $f $RUN/CROCO_FILES/$(basename $f); done
test -e $NB/ERA5 && ln -s "$(readlink -f $NB/ERA5)" $RUN/ERA5
cp $EXE $RUN/croco_model
chmod 0555 $RUN/croco_model
module purge
module load @MODULES@
cd $RUN
ulimit -s unlimited
{ hostname; lscpu; scontrol show job $SLURM_JOB_ID; module list; } > EVIDENCE/environment.txt 2>&1
T0=$(date +%s.%N)
set +e
srun --mpi=pmi2 --ntasks=$SLURM_NTASKS --cpus-per-task=1 --cpu-bind=cores --distribution=block:cyclic --kill-on-bad-exit=1 \
     ./croco_model croco.in 2> croco.err | while IFS= read -r l; do echo "$(date +%s.%N) $l"; done > croco.out.ts
ST=${PIPESTATUS[0]}
set -e
T1=$(date +%s.%N)
sed 's/^[0-9.]* //' croco.out.ts > croco.out
grep -q 'MAIN: DONE' croco.out || ST=${ST/#0/99}
if grep -Eqi 'blow[[:space:]*_-]*up|segmentation fault|forrtl: severe|error termination' croco.out croco.err; then ST=98; fi
FIRST=$(grep -m1 -E '^[0-9.]+ +[0-9]+ +[0-9]+\.[0-9]+' croco.out.ts | cut -d' ' -f1)
echo "variant=$NAME job=$SLURM_JOB_ID status=$ST ranks=$SLURM_NTASKS node=$SLURM_JOB_NODELIST $(awk -v a=$T0 -v b=$T1 -v f=${FIRST:-0} -v h=@HOURS@ 'BEGIN{printf "wall_s=%.0f init_s=%.0f s_per_model_day_incl_init=%.0f", b-a, (f>0?f-a:-1), (b-a)*24/h}')" | tee EVIDENCE/result.txt
"@PY@" -B @ME@ check $RUN || true
exit $ST
'''


def submit():
    js = V / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    n3.req((N3 / 'BUILD_EXE').exists() and (INP / 'inputs_report.json').exists(), 'N3 build or inputs missing')
    diag()
    log = []
    for name in VARIANTS:
        log += configs(name)
    print('\n'.join(log), flush=True)
    (V / 'logs').mkdir(parents=True, exist_ok=True)
    me = HOME / 'n3c_variants.py'
    import shutil
    shutil.copyfile(Path(__file__).resolve(), me)
    s = V / 'run_variant.slurm'
    s.write_text(RUN.replace('@V@', str(V)).replace('@N3@', str(N3)).replace('@NB@', str(n3.nb32_run()))
                 .replace('@MODULES@', MODULES).replace('@PY@', str(PY)).replace('@ME@', str(me)).replace('@HOURS@', str(HOURS)))
    r = subprocess.run(['bash', '-n', str(s)], capture_output=True, text=True)
    n3.req(r.returncode == 0, r.stderr)
    jobs = {}
    for name in VARIANTS:
        r = subprocess.run(['sbatch', '--parsable', f'--job-name=ONEST_{name}', str(s), name], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'sbatch {name}: {r.stderr}')
        jobs[name] = r.stdout.strip().split(';')[0]
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', ' '.join(f'{k} {v}' for k, v in jobs.items()), '(each 2 model hours on one Turin node)')


def status():
    js = V / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    print('jobs', j)
    n3.sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%16,State,Elapsed,ExitCode,NodeList%16')
    for name, jid in j.items():
        rd = V / name / f'run_{jid}'
        print(f'\n===== {name} (job {jid})')
        if not rd.exists():
            print('not started'); continue
        n3.sh(f'cat {rd}/EVIDENCE/result.txt 2>/dev/null; grep -h -E "^check|CHECK" {V}/logs/ONEST_{name}_{jid}.out | cut -c1-900')
        n3.sh(f'grep -n -E "BLOW|VMAX|IMAX|NODE|IINT|MAIN: DONE|ERROR|not found" {rd}/croco.out | head -12; head -c 600 {rd}/croco.err')
        n3.sh(f'grep -E "^ *[0-9]+ +[0-9]+\\.[0-9]+ +[0-9.E+-]+ +[0-9.E+-]+" {rd}/croco.out | tail -n 9', 12)


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'status': status, 'diag': diag}[cmd]()
PYEOF
if ! sha256sum ~/n3c_variants.py | grep -q ^7293f1278e825957; then echo 'STOP: the script did not copy cleanly. Upload step N3c again.'
else $PY -B ~/n3c_variants.py submit 2>&1 | cut -c1-300; fi
