#!/bin/bash
# Step N4a: one AGRIF build per MPI layout (7 builds, 8 cores each, in parallel); safe to run while the N3e day runs go on
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n4_bench.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N4: CPU count and MPI layout benchmark.

    PY -B n4_bench.py builds   login node: queue one build per MPI layout (8 cores each, in parallel)
    PY -B n4_bench.py status   build states and results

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


if __name__ == '__main__':
    {'builds': builds, 'status': status}[sys.argv[1] if len(sys.argv) > 1 else 'status']()
PYEOF
if ! sha256sum ~/n4_bench.py | grep -q ^499225bdde754d34; then echo 'STOP: the script did not copy cleanly. Upload step N4a again.'
else $PY -B ~/n4_bench.py builds 2>&1 | cut -c1-300; fi
