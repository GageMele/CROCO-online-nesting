#!/bin/bash
# Step N4e: D2 surface check again; builds 3x32 and 2x48; 3 more timing runs of 6 layouts at 96 ranks, plus 2 whole-node runs
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n4_bench.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N4: CPU count and MPI layout benchmark.

    PY -B n4_bench.py builds   login node: queue one build per MPI layout (8 cores each, in parallel)
    PY -B n4_bench.py status   build states and results
    PY -B n4_bench.py runs     login node: D2 surface-current check of the 1-day run, then queue the timing runs
    PY -B n4_bench.py rstatus  timing table: every run, then per layout the fastest and median run
    PY -B n4_bench.py more     (N4e) D2 check again; builds 3x32 and 2x48; 3 more runs of the 6 best 96-rank layouts
                               and one whole-node (exclusive) 96-rank run of 4x24 and 8x12

N4c showed that runs share Turin nodes with other jobs and the same layout varied up to 2x (12x8: 5565 and 11040
s per model day), so N4e repeats each layout 3 more times, records the node load and the number of other jobs on
the node at the start, and ranks layouts by their fastest run (the least disturbed one).

Timing runs (N4c): the stable N3e setup (D1 dt 5 s, D2 dt 1.67 s; D1 dt 10 s blew up), 1 model hour from
1 July 2024, history off, energy lines every 10 model minutes. Seconds per model day are measured from the first
energy line (after initialisation) to the end. Every layout should give the same last energy lines (CROCO MPI
results do not depend on the layout); the table shows a short fingerprint of them.

CROCO fixes the MPI layout (NP_XI x NP_ETA) at compile time, and AGRIF splits every grid (D0, D1, D2) the same way,
so every layout needs its own executable. Each build is a copy of the N3 AGRIF source (the R4 source with AGRIF on,
EXACT_RESTART off, 12 x 8) with ONLY a final SPLITTING_X / SPLITTING_ETA override appended to cppdefs.h, as in the
D0 speed test (croco-parent-D0 scripts/perfbench). The compiled macros must equal the N3 build's apart from SPLITTING.

The grids: D0 576 x 448 (wide), D1 360 x 505 and D2 260 x 420 (tall). D2 takes 36 steps and D1 12 per D0 step,
so the tall child grids dominate the cost and layouts with more splits along eta may suit them better.
Everything is written under WORK/ONLINE_NEST_R1/n4_bench.
"""
import json
import subprocess
import sys
from pathlib import Path

P = Path('/ibex/project/c2383/CROCO_SETUP')
HOME = P / 'WORK/ONLINE_NEST_R1'
N3 = HOME / 'n3_smoke'
N4 = HOME / 'n4_bench'
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
GRIDS = {'D0': (576, 448), 'D1': (360, 505), 'D2': (260, 420)}  # interior xi x eta
LAYOUTS = ['8x6', '8x12', '6x16', '4x24', '12x16', '16x12', '8x24']  # 12x8 is the N3 build
DAY = N3 / 'day1'
HOURS = 1
# name: (layout, nodes, ranks per node, memory per node); 'b' runs repeat a layout to see the timing noise
RUNS = {'r12x8': ('12x8', 1, 96, '160G'), 'r12x8b': ('12x8', 1, 96, '160G'), 'r8x12': ('8x12', 1, 96, '160G'),
        'r8x12b': ('8x12', 1, 96, '160G'), 'r6x16': ('6x16', 1, 96, '160G'), 'r4x24': ('4x24', 1, 96, '160G'),
        'r8x6': ('8x6', 1, 48, '100G'), 'r12x16': ('12x16', 1, 192, '0'), 'r16x12': ('16x12', 1, 192, '0'),
        'r8x24': ('8x24', 1, 192, '0'), 'r12x16n2': ('12x16', 2, 96, '160G')}


def req(c, m):
    if not c:
        print('STOP:', m, flush=True)
        sys.exit(2)


def sh(c, n=40):
    print('$', c[:240], flush=True)
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    out = (r.stdout + r.stderr).rstrip().splitlines()
    print('\n'.join(out[:n]) + (f'\n... ({len(out) - n} more lines)' if len(out) > n else ''), flush=True)
    return r


def tiles(lay):
    """Largest tile (interior cells) per grid, as MPI_Setup.F splits it."""
    px, pe = map(int, lay.split('x'))
    return {g: (-(-L // px), -(-M // pe)) for g, (L, M) in GRIDS.items()}


BUILD = r'''#!/bin/bash
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --export=NONE
#SBATCH --output=@N4@/logs/%x_%j.out
#SBATCH --error=@N4@/logs/%x_%j.err
# One AGRIF build per MPI layout: the N3 source with only a final SPLITTING override. Usage: sbatch build.slurm 8x12
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1
L=$1; PX=${L%x*}; PE=${L#*x}
S=@SRC@
B=@N4@/builds/$L/$SLURM_JOB_ID
test ! -e $B
mkdir -p $B/EVIDENCE
cp -a $S/SOURCE $B/SOURCE
chmod -R u+w $B/SOURCE
cat >> $B/SOURCE/OCEAN/cppdefs.h <<EOF

/* ============================================================
   ONLINE_NEST_R1 N4 layout build: final MPI decomposition
   NP_XI=$PX, NP_ETA=$PE, NNODES=$((PX*PE)) (all grids)
   ============================================================ */
#undef SPLITTING_X
#undef SPLITTING_ETA
#define SPLITTING_X $PX
#define SPLITTING_ETA $PE
EOF
c=$(grep -c "$S" $B/SOURCE/OCEAN/jobcomp || true)
sed -i "s|$S|$B|g" $B/SOURCE/OCEAN/jobcomp
echo "jobcomp_paths_redirected=$c" | tee $B/EVIDENCE/jobcomp_paths.txt
test $c -ge 4
grep -n -E '^(SOURCE|SCRDIR|RUNDIR|ROOT_DIR)=' $B/SOURCE/OCEAN/jobcomp
module purge
module load @MODULES@
cd $B/SOURCE/OCEAN
set +e
./jobcomp --jobs $SLURM_CPUS_PER_TASK > $B/EVIDENCE/jobcomp.stdout 2> $B/EVIDENCE/jobcomp.stderr
st=$?
set -e
echo "compile_exit_status=$st"
if [ $st -ne 0 ] || [ ! -x $B/croco ]; then
  echo "BUILD_FAILED"; grep -n -i -E "error|undefined|cannot" $B/EVIDENCE/jobcomp.stdout $B/EVIDENCE/jobcomp.stderr | head -30
  tail -20 $B/EVIDENCE/jobcomp.stderr; exit 1
fi
cpp -dM -I $B/COMPILE $B/COMPILE/cppdefs.h | sort > $B/EVIDENCE/compiled_cpp_macros.txt
grep -Eq "^#define SPLITTING_X $PX\$" $B/EVIDENCE/compiled_cpp_macros.txt
grep -Eq "^#define SPLITTING_ETA $PE\$" $B/EVIDENCE/compiled_cpp_macros.txt
diff <(grep -v SPLITTING $S/EVIDENCE/compiled_cpp_macros.txt) <(grep -v SPLITTING $B/EVIDENCE/compiled_cpp_macros.txt) \
     > $B/EVIDENCE/macro_diff_vs_N3.txt || true
if [ -s $B/EVIDENCE/macro_diff_vs_N3.txt ]; then
  echo "STOP: compiled keys differ from the N3 build beyond the layout:"; cat $B/EVIDENCE/macro_diff_vs_N3.txt; exit 1
fi
ldd $B/croco > $B/EVIDENCE/executable_ldd.txt
! grep -q 'not found' $B/EVIDENCE/executable_ldd.txt
chmod 0555 $B/croco
echo $B/croco > @N4@/builds/$L/EXE
echo "BUILD_OK layout=$L exe=$B/croco sha=$(sha256sum $B/croco | cut -c1-16)"
'''


def builds():
    js = N4 / 'builds.json'
    req(not js.exists(), f'{js} exists: builds already submitted (use the status step)')
    exe = Path((N3 / 'BUILD_EXE').read_text().strip())
    src = exe.parent
    req(exe.exists() and (src / 'SOURCE/OCEAN/jobcomp').exists() and (src / 'EVIDENCE/compiled_cpp_macros.txt').exists(),
        f'N3 build {src} incomplete')
    print(f'N3 build (12x8): {src}')
    sh(f'grep -n -E "^ *# *(define|undef) +(SPLITTING_X|SPLITTING_ETA|AGRIF|AGRIF_2WAY|EXACT_RESTART)\\b" {src}/SOURCE/OCEAN/cppdefs.h')
    print('layout   ranks   largest tile (xi x eta interior cells) D0 / D1 / D2')
    for lay in ['12x8'] + LAYOUTS:
        t = tiles(lay)
        print(f'  {lay:6s} {eval(lay.replace("x", "*")):5d}   ' + ' / '.join(f'{a} x {b}' for a, b in t.values()))
        req(min(min(v) for v in t.values()) >= 8, f'{lay}: a tile is smaller than 8 cells')
    (N4 / 'logs').mkdir(parents=True, exist_ok=True)
    s = N4 / 'build.slurm'
    s.write_text(BUILD.replace('@N4@', str(N4)).replace('@SRC@', str(src)).replace('@MODULES@', MODULES))
    r = subprocess.run(['bash', '-n', str(s)], capture_output=True, text=True)
    req(r.returncode == 0, r.stderr)
    import shutil
    shutil.copyfile(Path(__file__).resolve(), HOME / 'n4_bench.py')
    jobs = {}
    for lay in LAYOUTS:
        r = subprocess.run(['sbatch', '--parsable', f'--job-name=ONEST_b{lay}', str(s), lay], capture_output=True, text=True)
        req(r.returncode == 0, f'sbatch {lay}: {r.stderr}')
        jobs[lay] = r.stdout.strip().split(';')[0]
    js.write_text(json.dumps(jobs))
    print('SUBMITTED builds', ' '.join(f'{k} {v}' for k, v in jobs.items()))


def status():
    js = N4 / 'builds.json'
    req(js.exists(), 'builds not submitted yet')
    j = json.loads(js.read_text())
    sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%16,State,Elapsed,ExitCode')
    for lay, jid in j.items():
        sh(f'grep -h -E "BUILD_OK|BUILD_FAILED|STOP|redirected|compile_exit" {N4}/logs/ONEST_b{lay}_{jid}.out; '
           f'tail -n 4 {N4}/logs/ONEST_b{lay}_{jid}.err', 12)


RUN = r'''#!/bin/bash
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --constraint=cpu_amd_epyc_9655
#SBATCH --cpus-per-task=1
#SBATCH --time=01:30:00
#SBATCH --export=NONE
#SBATCH --output=@N4@/logs/%x_%j.out
#SBATCH --error=@N4@/logs/%x_%j.err
# One N4 timing run: 1 model hour from 1 July 2024, history off. Usage: sbatch --nodes N --ntasks-per-node R run.slurm NAME LAYOUT
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 FORT_BUFFERED=false SLURM_EXPORT_ENV=ALL
NAME=$1; L=$2; PX=${L%x*}; PE=${L#*x}
test $SLURM_NTASKS -eq $((PX*PE))
NB=@NB@
INP=@N3@/inputs
if [ $L = 12x8 ]; then EXE=$(cat @N3@/BUILD_EXE); else EXE=$(cat @N4@/builds/$L/EXE); fi
RUN=@N4@/runs/$NAME/$SLURM_JOB_ID
test ! -e $RUN
mkdir -p $RUN/CROCO_FILES $RUN/EVIDENCE
cp @N4@/cfg/croco.in* @N4@/cfg/AGRIF_FixedGrids.in $RUN/
for f in $NB/CROCO_FILES/*; do ln -s "$(readlink -f $f)" $RUN/CROCO_FILES/$(basename $f); done
for f in $INP/CROCO_FILES/*; do ln -s $f $RUN/CROCO_FILES/$(basename $f); done
test -e $NB/ERA5 && ln -s "$(readlink -f $NB/ERA5)" $RUN/ERA5
cp $EXE $RUN/croco_model
chmod 0555 $RUN/croco_model
module purge
module load @MODULES@
cd $RUN
ulimit -s unlimited
{ hostname; lscpu; scontrol show job $SLURM_JOB_ID; module list; echo exe=$EXE; } > EVIDENCE/environment.txt 2>&1
LOAD=$(cut -d' ' -f1 /proc/loadavg); OTHER=$(squeue -h -w $(hostname -s) -o %i 2>/dev/null | grep -v -c "^$SLURM_JOB_ID\$" || true)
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
FP=$(grep -E '^ *[0-9]+ +[0-9]+\.[0-9]+ +[0-9.E+-]+ +[0-9.E+-]+' croco.out | tail -n 3 | md5sum | cut -c1-8)
echo "name=$NAME layout=$L job=$SLURM_JOB_ID status=$ST ranks=$SLURM_NTASKS nodes=$SLURM_JOB_NUM_NODES nodelist=$SLURM_JOB_NODELIST fingerprint=$FP load_at_start=$LOAD other_jobs_on_node=$OTHER $(awk -v a=$T0 -v b=$T1 -v f=${FIRST:-0} -v h=@HOURS@ 'BEGIN{printf "wall_s=%.0f init_s=%.0f s_per_model_day=%.0f", b-a, (f>0?f-a:-1), (f>0?(b-f)*24/h:-1)}')" | tee EVIDENCE/result.txt
exit $ST
'''


def cfg():
    """croco.in files of the N3e day_ref run, shortened to 1 hour, history off, energy lines every 10 minutes."""
    import importlib.util
    spec = importlib.util.spec_from_file_location('n3s', HOME / 'n3_smoke.py'); n3 = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(HOME)); spec.loader.exec_module(n3)
    src, d = DAY / 'day_ref', N4 / 'cfg'
    d.mkdir(parents=True, exist_ok=True)
    fx = (src / 'AGRIF_FixedGrids.in').read_text()
    req(fx.split('\n')[1].split()[-2:] == ['12', '12'] and fx.split('\n')[3].split()[-2:] == ['3', '3'], 'day_ref refinements are not 12 and 3')
    (d / 'AGRIF_FixedGrids.in').write_text(fx)
    log = []
    for lev, sfx, n in ((0, '', 1), (1, '.1', 12), (2, '.2', 36)):  # steps per model minute
        lines = (src / f'croco.in{sfx}').read_text().split('\n')
        dt = {0: '60', 1: '5', 2: '1.66666666666667'}[lev]
        for h, nw in (('time_stepping:', [f'{HOURS * 60 * n} {dt} 30 {10 * n}']), ('history:', [f'F {60 * n} 0', f'croco_his.nc{sfx}'])):
            old = n3.block(lines, h, nw)
            log.append(f'D{lev} {h:15s} {" | ".join(old)} -> {" | ".join(nw)}')
        (d / f'croco.in{sfx}').write_text('\n'.join(lines))
    print('timing-run croco.in changes (from the N3e day_ref run):\n  ' + '\n  '.join(log), flush=True)
    return n3


def load_n3():
    import importlib.util
    spec = importlib.util.spec_from_file_location('n3s', HOME / 'n3_smoke.py'); n3 = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(HOME)); spec.loader.exec_module(n3)
    return n3


def d2check(n3):
    """Why D2 surface currents grow late in the day_ref run: D2 against D1 at the same places, and the forcing."""
    from netCDF4 import Dataset
    import numpy as np
    j = json.loads((DAY / 'jobs.json').read_text())
    rd = DAY / 'day_ref' / f'run_{j["day_ref"]}'
    g1, g2 = n3.grid(rd / 'CROCO_FILES/croco_grd.nc.1'), n3.grid(rd / 'CROCO_FILES/croco_grd.nc.2')
    m2 = g2['mask_rho'] > 0
    ii = np.clip(np.searchsorted(g1['lon_rho'][0], g2['lon_rho']), 0, g1['h'].shape[1] - 1)
    jj = np.clip(np.searchsorted(g1['lat_rho'][:, 0], g2['lat_rho']), 0, g1['h'].shape[0] - 1)
    with Dataset(rd / 'croco_his.nc.1') as d1, Dataset(rd / 'croco_his.nc.2') as d2:
        print('\n--- D2 surface check (day_ref run). Variables in the D2 history file:', ' '.join(d2.variables), flush=True)
        print('rec  D2 surface speed p50/p99/max | D1 surface speed at the same places p50/p99/max | D2 cells > 1.5 m/s: '
              'D1 speed there p50 | D2 SST min/max, D1 SST min/max (same places) | wind stress max D2 / D1 (N/m2)', flush=True)
        for r in (6, 12, 16, 18, 19, 20, 21, 22, 23, 24):
            def surf(ds):
                u = np.ma.filled(ds['u'][r, -1], 0.); v = np.ma.filled(ds['v'][r, -1], 0.)
                s = np.zeros(u.shape[:1] + (u.shape[1] + 1,))
                s[:, 1:-1] = np.hypot(0.5 * (u[:, 1:] + u[:, :-1]), 0)
                vv = np.zeros_like(s); vv[1:-1] = 0.5 * (v[1:] + v[:-1])
                return np.hypot(s, vv), np.ma.filled(ds['temp'][r, -1], np.nan)
            s2, t2 = surf(d2); s1, t1 = surf(d1)
            s1at, t1at = s1[jj, ii][m2], t1[jj, ii][m2]
            f = s2[m2] > 1.5
            def tau(ds):
                if 'sustr' not in ds.variables:
                    return float('nan')
                return float(np.nanmax(np.hypot(np.ma.filled(ds['sustr'][r], 0.)[:-1, :], np.ma.filled(ds['svstr'][r], 0.)[:, :-1])))
            pr = lambda a: '/'.join(f'{x:.2f}' for x in (np.percentile(a, 50), np.percentile(a, 99), a.max()))
            print(f'{r:3d}  {pr(s2[m2])} | {pr(s1at)} | {int(f.sum()):6d}: {np.median(s1at[f]) if f.any() else float("nan"):.2f} | '
                  f'{np.nanmin(t2[m2]):.2f}/{np.nanmax(t2[m2]):.2f}, {np.nanmin(t1at):.2f}/{np.nanmax(t1at):.2f} | {tau(d2):.3f} / {tau(d1):.3f}', flush=True)
    # the persistent D1 bottom jet next to its boundary (38.80 E 22.74 N): D1 and D0 depths there
    g0 = n3.grid(rd / 'CROCO_FILES/croco_grd.nc')
    J = int(np.argmin(np.abs(g1['lat_rho'][:, 0] - 22.7402))); I = int(np.argmin(np.abs(g1['lon_rho'][0] - 38.8008)))
    J0 = int(np.argmin(np.abs(g0['lat_rho'][:, 0] - 22.7402))); I0 = int(np.argmin(np.abs(g0['lon_rho'][0] - 38.8008)))
    print(f'D1 jet cell (j {J} of {g1["h"].shape[0]}, i {I} of {g1["h"].shape[1]}); D1 h rows j {J + 2}..{J - 3}, i {I - 5}..{I + 5}:')
    M1, L1 = g1['h'].shape
    for y in range(min(J + 2, M1 - 1), max(J - 4, -1), -1):
        print('   ' + ' '.join(f'{g1["h"][y, x]:4.0f}' if g1['mask_rho'][y, x] > 0 else '  ##' for x in range(max(I - 5, 0), min(I + 6, L1))))
    print(f'D0 h around it (1 km, rows j {J0 + 1}..{J0 - 1}): ' + str(np.round(g0['h'][max(J0 - 1, 0):J0 + 2, max(I0 - 2, 0):I0 + 3][::-1]).astype(int).tolist()), flush=True)


def runs():
    js = N4 / 'runs.json'
    req(not js.exists(), f'{js} exists: timing runs already submitted (use the status step)')
    for lay in LAYOUTS:
        req((N4 / 'builds' / lay / 'EXE').exists(), f'build {lay} missing')
    n3 = cfg()
    try:
        d2check(n3)
    except Exception as e:  # the check is informative only
        print('D2 check failed:', repr(e), flush=True)
    import shutil
    shutil.copyfile(Path(__file__).resolve(), HOME / 'n4_bench.py')
    s = N4 / 'run.slurm'
    s.write_text(RUN.replace('@N4@', str(N4)).replace('@N3@', str(N3)).replace('@NB@', str(n3.nb32_run()))
                 .replace('@MODULES@', MODULES).replace('@HOURS@', str(HOURS)))
    r = subprocess.run(['bash', '-n', str(s)], capture_output=True, text=True)
    req(r.returncode == 0, r.stderr)
    jobs = {}
    for name, (lay, nodes, rpn, mem) in RUNS.items():
        a = ['sbatch', '--parsable', f'--job-name=ONEST_{name}', f'--nodes={nodes}', f'--ntasks-per-node={rpn}', f'--mem={mem}']
        if rpn == 192:
            a.append('--exclusive')
        r = subprocess.run(a + [str(s), name, lay], capture_output=True, text=True)
        req(r.returncode == 0, f'sbatch {name}: {r.stderr}')
        jobs[name] = r.stdout.strip().split(';')[0]
        print(f'  {name:9s} layout {lay:5s} {nodes} node(s) x {rpn} ranks  job {jobs[name]}', flush=True)
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', len(jobs), 'timing runs (1 model hour each; the 192-rank runs need a whole Turin node and may wait longer)')


def rstatus():
    js = N4 / 'runs.json'
    req(js.exists(), 'timing runs not submitted yet')
    j = json.loads(js.read_text())
    sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%16,State,Elapsed,ExitCode,NodeList%22', 20)
    rows = []
    for name, jid in j.items():
        f = N4 / 'runs' / name / jid / 'EVIDENCE/result.txt'
        if not f.exists():
            print(f'{name}: no result yet'); continue
        kv = dict(x.split('=', 1) for x in f.read_text().split() if '=' in x)
        rows.append(kv)
    print('\nname       layout ranks nodes status  s/model-day  core-h/model-day  wall_s init_s  fingerprint  node            load other_jobs')
    for kv in sorted(rows, key=lambda k: float(k['s_per_model_day']) if k['status'] == '0' else 1e9):
        spd = float(kv['s_per_model_day'])
        print(f"{kv['name']:10s} {kv['layout']:6s} {kv['ranks']:>5s} {kv['nodes']:>5s} {kv['status']:>6s} {spd:12.0f} {spd * int(kv['ranks']) / 3600:17.1f} "
              f"{kv['wall_s']:>7s} {kv['init_s']:>6s}  {kv['fingerprint']}  {kv['nodelist'][:15]:15s} {kv.get('load_at_start', '-'):>5s} {kv.get('other_jobs_on_node', '-'):>3s}")
    import statistics
    by = {}
    for kv in rows:
        if kv['status'] == '0':
            by.setdefault((kv['layout'], kv['ranks'], kv['nodes'], kv['name'].endswith('x')), []).append(float(kv['s_per_model_day']))
    print('\nper layout (successful runs): fastest and median s per model day, hours per model day and core-hours per model day at the fastest')
    print('layout ranks nodes whole-node runs fastest median  h/day core-h/day')
    for (lay, rk, nd, ex), v in sorted(by.items(), key=lambda x: min(x[1])):
        print(f'{lay:6s} {rk:>5s} {nd:>5s} {"yes" if ex else "no":>10s} {len(v):4d} {min(v):7.0f} {statistics.median(v):6.0f} {min(v) / 3600:6.2f} {min(v) * int(rk) / 3600:9.1f}')
    for name, jid in j.items():
        rd = N4 / 'runs' / name / jid
        if (rd / 'EVIDENCE/result.txt').exists() and 'status=0' not in (rd / 'EVIDENCE/result.txt').read_text():
            sh(f'grep -n -E "BLOW|VMAX|IMAX|NODE|IINT|ERROR" {rd}/croco.out | head -8; head -c 400 {rd}/croco.err', 12)


NEW = ['3x32', '2x48']
REPEAT = ['4x24', '8x12', '12x8', '6x16', '3x32', '2x48']


def more():
    js, mj = N4 / 'runs.json', N4 / 'more.json'
    req(js.exists() and not mj.exists(), 'N4c runs missing, or N4e already submitted (use the status step)')
    n3 = load_n3()
    try:
        d2check(n3)
    except Exception as e:
        print('D2 check failed:', repr(e), flush=True)
    print('\nlayout   ranks   largest tile (xi x eta interior cells) D0 / D1 / D2')
    for lay in NEW:
        t = tiles(lay)
        print(f'  {lay:6s} {eval(lay.replace("x", "*")):5d}   ' + ' / '.join(f'{a} x {b}' for a, b in t.values()))
        req(min(min(v) for v in t.values()) >= 8, f'{lay}: a tile is smaller than 8 cells')
    import shutil
    shutil.copyfile(Path(__file__).resolve(), HOME / 'n4_bench.py')
    s = N4 / 'run2.slurm'
    s.write_text(RUN.replace('@N4@', str(N4)).replace('@N3@', str(N3)).replace('@NB@', str(n3.nb32_run()))
                 .replace('@MODULES@', MODULES).replace('@HOURS@', str(HOURS)))
    r = subprocess.run(['bash', '-n', str(s)], capture_output=True, text=True)
    req(r.returncode == 0, r.stderr)

    def sb(*a):
        r = subprocess.run(['sbatch', '--parsable', *a], capture_output=True, text=True)
        req(r.returncode == 0, f'sbatch {a}: {r.stderr}')
        return r.stdout.strip().split(';')[0]
    built = {}
    for lay in NEW:
        req(not (N4 / 'builds' / lay / 'EXE').exists(), f'{lay} already built')
        built[lay] = sb(f'--job-name=ONEST_b{lay}', str(N4 / 'build.slurm'), lay)
    print('builds', built, flush=True)
    jobs = {}
    for k in ('c', 'd', 'e'):
        for lay in REPEAT:
            dep = [f'--dependency=afterok:{built[lay]}'] if lay in built else []
            name = f'r{lay}{k}'
            jobs[name] = sb(f'--job-name=ONEST_{name}', '--nodes=1', '--ntasks-per-node=96', '--mem=160G', *dep, str(s), name, lay)
    for lay in ('4x24', '8x12'):
        name = f'r{lay}x'
        jobs[name] = sb(f'--job-name=ONEST_{name}', '--nodes=1', '--ntasks-per-node=96', '--mem=0', '--exclusive', str(s), name, lay)
    mj.write_text(json.dumps({'builds': built, 'runs': jobs}))
    allj = json.loads(js.read_text()); allj.update(jobs); js.write_text(json.dumps(allj))
    print('SUBMITTED', len(jobs), 'timing runs:', ' '.join(f'{k} {v}' for k, v in jobs.items()))
    print('(names ending x run alone on a whole node and may wait long; the others start when a shared node is free)')


if __name__ == '__main__':
    {'builds': builds, 'status': status, 'runs': runs, 'rstatus': rstatus, 'more': more}[sys.argv[1] if len(sys.argv) > 1 else 'status']()
PYEOF
if ! sha256sum ~/n4_bench.py | grep -q ^0e2c4e72e3fc588a; then echo 'STOP: the script did not copy cleanly. Upload step N4e again.'
else $PY -B ~/n4_bench.py more 2>&1 | cut -c1-400; fi
