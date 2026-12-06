#!/bin/bash
# Step N6a: one build with explicit lateral viscosity, then four 1-model-day runs testing viscosity and background mixing against the D2 surface jets
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n6_mix.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N6: damp the D2 surface jets with explicit viscosity and background mixing.

    PY -B n6_mix.py submit       login node: one build (UV_VIS2) and four 1-model-day runs after it
    PY -B n6_mix.py check RUN    (end of each run) checks and the hourly current summary (from n5_fix.py)
    PY -B n6_mix.py status       job states and the hourly summary of each run next to the blendsm run of N5

What N5c showed:
  - The executable has SPONGE_GRID, so CROCO sets the sponge width from the grid and ignores croco.in's sponge line;
    that is why blendsm and all (only the sponge line differed) gave identical results.
  - The D2 surface jets are not edge effects: only about 20% of the fast cells are within 20 cells of an edge. They sit
    near 38.92 E 22.22-22.28 N over 500-600 m of water, only in the top few metres (surface 1.5-2.7 m/s, mid-depth and
    bottom under 1 m/s), and the wind stress there is weak (under 0.05 N/m2).
  - The children run with no explicit lateral viscosity (UV_VIS2 not compiled, VISC2 0) and zero background vertical
    mixing (Akv_bak 0, Akt_bak 0); only the UP3 advection scheme and KPP damp them.

Four runs, all on the N5 blendsm grids (which blew up at hour 17.5 in N5, reproducibly), same start, forcing and steps
(D0 60 s, D1 5 s, D2 1.67 s), 96 ranks in the 4x24 layout, hourly history:
  akv       N3 executable; D1 and D2 background mixing Akv_bak 1e-4, Akt_bak 1e-5 m2/s
  visc      UV_VIS2 executable; lateral viscosity D1 10, D2 2 m2/s (D0 kept at 0, so D0 is unchanged)
  visc_hi   UV_VIS2 executable; D1 20, D2 5 m2/s
  visc_akv  visc plus akv
Everything is written under WORK/ONLINE_NEST_R1/n6_mix.
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

P = Path('/ibex/project/c2383/CROCO_SETUP')
HOME = P / 'WORK/ONLINE_NEST_R1'
N3 = HOME / 'n3_smoke'
N4 = HOME / 'n4_bench'
N5 = HOME / 'n5_fix'
N6 = HOME / 'n6_mix'
PY = P / 'ENVS/croco_pyenv/bin/python'
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n5_fix as n5  # noqa: E402

LAYOUT = '4x24'
AKV = '1.d-4   30*1.d-5'
RUNS = {  # name: (UV_VIS2 build?, {grid: VISC2}, background mixing on D1 and D2?)
    'akv': (False, None, True),
    'visc': (True, {0: '0.', 1: '10.', 2: '2.'}, False),
    'visc_hi': (True, {0: '0.', 1: '20.', 2: '5.'}, False),
    'visc_akv': (True, {0: '0.', 1: '10.', 2: '2.'}, True),
}

BUILD = r'''#!/bin/bash
#SBATCH --job-name=ONEST_n6build
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --export=NONE
#SBATCH --output=@N6@/logs/%x_%j.out
#SBATCH --error=@N6@/logs/%x_%j.err
# The N4 4x24 build with explicit lateral viscosity (UV_VIS2) added, nothing else.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1
S=@SRC@
B=@N6@/build/$SLURM_JOB_ID
test ! -e $B
mkdir -p $B/EVIDENCE
cp -a $S/SOURCE $B/SOURCE
chmod -R u+w $B/SOURCE
cat >> $B/SOURCE/OCEAN/cppdefs.h <<EOF2

/* ============================================================
   ONLINE_NEST_R1 N6: explicit Laplacian lateral viscosity (VISC2 per grid in croco.in*)
   ============================================================ */
#define UV_VIS2
EOF2
c=$(grep -c "$S" $B/SOURCE/OCEAN/jobcomp || true)
sed -i "s|$S|$B|g" $B/SOURCE/OCEAN/jobcomp
echo "jobcomp_paths_redirected=$c"
test $c -ge 4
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
grep -Eq "^#define UV_VIS2( |$)" $B/EVIDENCE/compiled_cpp_macros.txt
diff $S/EVIDENCE/compiled_cpp_macros.txt $B/EVIDENCE/compiled_cpp_macros.txt > $B/EVIDENCE/macro_diff_vs_4x24.txt || true
echo "compiled keys added or removed against the 4x24 build:"; grep '^[<>]' $B/EVIDENCE/macro_diff_vs_4x24.txt
ldd $B/croco > $B/EVIDENCE/executable_ldd.txt
! grep -q 'not found' $B/EVIDENCE/executable_ldd.txt
chmod 0555 $B/croco
echo $B/croco > @N6@/build/EXE
echo "BUILD_OK exe=$B/croco sha=$(sha256sum $B/croco | cut -c1-16)"
'''

RUN = n5.RUN.replace('@N5@', '@N6@').replace('EXE=$(cat @N4@/builds/@LAYOUT@/EXE)', 'EXE=$(cat $(cat $CFG/EXEFILE))') \
    .replace('One N5 run', 'One N6 run')


def configs():
    src = N5 / 'cfg' / 'blendsm'
    n3.req((src / 'GRIDS').read_text().strip() != '', 'blendsm config has no grids')
    log = []
    for name, (vis, visc, akv) in RUNS.items():
        d = N6 / 'cfg' / name
        d.mkdir(parents=True, exist_ok=True)
        for f in ('AGRIF_FixedGrids.in', 'GRIDS'):
            shutil.copyfile(src / f, d / f)
        (d / 'EXEFILE').write_text(str(N6 / 'build/EXE') if vis else str(N4 / 'builds' / LAYOUT / 'EXE'))
        for k, sfx in ((0, ''), (1, '.1'), (2, '.2')):
            lines = (src / f'croco.in{sfx}').read_text().split('\n')
            ch = []
            if visc is not None:
                old = n3.block(lines, 'lateral_visc:', [f'{visc[k]}   0.'])
                ch.append(f'lateral_visc {old[0].strip()} -> {visc[k]} 0.')
            if akv and k > 0:
                old = n3.block(lines, 'vertical_mixing:', [AKV])
                ch.append(f'vertical_mixing {old[0].strip()} -> {AKV}')
            if not ch:  # print the current values so they are on record
                for h in ('lateral_visc:', 'vertical_mixing:'):
                    i = next(i for i, x in enumerate(lines) if x.startswith(h))
                    ch.append(f'{h} {lines[i + 1].strip()} (unchanged)')
            (d / f'croco.in{sfx}').write_text('\n'.join(lines))
            log.append(f'{name:9s} D{k}: ' + '; '.join(ch))
    print('\n'.join(log), flush=True)


def check(rd):
    n5.check(rd)


def submit():
    js = N6 / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    exe4 = Path((N4 / 'builds' / LAYOUT / 'EXE').read_text().strip())
    src = exe4.parent
    n3.req((src / 'SOURCE/OCEAN/jobcomp').exists() and (src / 'EVIDENCE/compiled_cpp_macros.txt').exists(), f'{src} incomplete')
    n3.sh(f'grep -E "UV_VIS|UV_MIX|SPONGE" {src}/EVIDENCE/compiled_cpp_macros.txt')
    (N6 / 'logs').mkdir(parents=True, exist_ok=True)
    (N6 / 'build').mkdir(parents=True, exist_ok=True)
    configs()
    me = HOME / 'n6_mix.py'
    shutil.copyfile(Path(__file__).resolve(), me)

    def render(t):
        return (t.replace('@N6@', str(N6)).replace('@N3@', str(N3)).replace('@NB@', str(n3.nb32_run())).replace('@SRC@', str(src))
                .replace('@MODULES@', MODULES).replace('@PY@', str(PY)).replace('@ME@', str(me)))
    for name, t in (('build.slurm', BUILD), ('run.slurm', RUN)):
        (N6 / name).write_text(render(t))
        r = subprocess.run(['bash', '-n', str(N6 / name)], capture_output=True, text=True)
        n3.req(r.returncode == 0, r.stderr)
        n3.req('@' not in (N6 / name).read_text().replace('@MODULES@', ''), f'{name}: unreplaced placeholder')

    def sb(*a):
        r = subprocess.run(['sbatch', '--parsable', *a], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'sbatch {a}: {r.stderr}')
        return r.stdout.strip().split(';')[0]
    jb = sb(str(N6 / 'build.slurm'))
    jobs = {'build': jb}
    for name, (vis, _, _) in RUNS.items():
        dep = [f'--dependency=afterok:{jb}'] if vis else []
        jobs[name] = sb(f'--job-name=ONEST_n6{name}', *dep, str(N6 / 'run.slurm'), name)
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', ' '.join(f'{k} {v}' for k, v in jobs.items()), '(runs: 1 model day each, about 1.5 h once started)')


def status():
    js = N6 / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    n3.sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%18,State,Elapsed,ExitCode,NodeList%16')
    n3.sh(f'grep -h -E "BUILD|compiled keys|^[<>]|STOP|exit_status" {N6}/logs/ONEST_n6build_{j["build"]}.out | cut -c1-300; '
          f'tail -n 3 {N6}/logs/ONEST_n6build_{j["build"]}.err', 20)
    j5 = json.loads((N5 / 'jobs.json').read_text())
    print(f'\n===== reference: N5 blendsm (job {j5["blendsm"]}, no viscosity, no background mixing; blew up at hour 17.5)')
    n3.sh(f'sed -n "/--- hourly currents/,\\$p" {N5}/logs/ONEST_n5blendsm_{j5["blendsm"]}.out', 30)
    for name in RUNS:
        jid = j[name]; rd = N6 / 'runs' / name / jid
        print(f'\n===== {name} (job {jid})')
        if not (rd / 'EVIDENCE/result.txt').exists():
            print('no result yet' + (' (running or waiting)' if not rd.exists() or not (rd / 'croco.out').exists() else ''))
            continue
        n3.sh(f'cat {rd}/EVIDENCE/result.txt; grep -h -E "^check|CHECK" {N6}/logs/ONEST_n6{name}_{jid}.out | cut -c1-600')
        n3.sh(f'grep -n -E "BLOW|VMAX|IMAX|NODE|IINT|ERROR" {rd}/croco.out | head -8', 8)
        n3.sh(f'sed -n "/--- hourly currents/,\\$p" {N6}/logs/ONEST_n6{name}_{jid}.out', 30)


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'status': status}[cmd]()
PYEOF
echo "$(sha256sum ~/n6_mix.py | cut -c1-16) (expected f1b245ccdff15cf4)"
cd ~ && $PY -B ~/n6_mix.py submit 2>&1 | cut -c1-400
