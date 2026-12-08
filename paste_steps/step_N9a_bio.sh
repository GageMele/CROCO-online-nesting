#!/bin/bash
# Step N9a: 3-day online-nested NPZD functional test (needs the July 2024 D0 bio start and boundary files from the NPZD work)
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
echo "N8 D0 start:"; grep -A2 "^initial:" $P/WORK/ONLINE_NEST_R1/n8_nudge/cfg/nudge/croco.in
cat > ~/n9_bio.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N9: 3-day functional test with the NPZD biogeochemistry on all grids.

    PY -B n9_bio.py submit      login node: checks the D0 bio start and boundary files, then queues the build, the
                                inputs job (child bio initial values) and the 3-day run, each after the one before
    PY -B n9_bio.py inputs      (job) child initial files with bio tracers interpolated from the D0 bio start file
    PY -B n9_bio.py check RUN   (end of the run) current summary, bio tracer checks on every grid, physics vs N8
    PY -B n9_bio.py status      job states, build log, inputs log and the checks

Setup = the N8 working setup (N8 run "nudge": blendsm grids, 4x24 layout on 96 ranks, VISC2 D0 0 / D1 10 / D2 2 m2/s,
D2 nudg_cof 0.0833 1 0.0833 1, dt 60 / 5 / 1.67 s, from 1 July 2024, 3 model days, history every 3 h) plus the D0
NPZD biology of GageMele/croco-biogeochemical-coupling, build G3k: BIOLOGY, BIO_NChlPZD (with OXYGEN) and, from its
three positivity source edits copied verbatim from ibex/g3k/g3k_build.slurm, FCT vertical advection with guarded
limiter divisions, an upwind predictor vertical flux and a column-conserving clip, all for bio tracers only.
The build is the N6 UV_VIS2 source (the executable N8 "nudge" ran) with only those changes.

D0 starts from croco_rst_npzd_start_2024-07.nc (the nb32 restart that N8 used, with the six bio tracers added) and
uses croco_bry_npzd_Y2024M07.nc (nb32's July boundary file with bio added), both made by the NPZD work in
WORK/D0_NPZD_R1/inputs_nest_2024-07. D1 and D2 bio initial values are interpolated from that D0 state like
temperature (horizontal linear, land filled from the nearest ocean, vertical linear onto the child's s-levels);
their physics initial values are the N5 blendsm files N8 used. AGRIF gives the children their bio boundaries.

Pass criteria: no blow-up; every bio tracer finite and min > -1e-3 on all three grids at every record; physics
(zeta, u, v, temp, salt) unchanged against N8 "nudge" (same start, same layout); extra cost against N8 reported.
Everything is written under WORK/ONLINE_NEST_R1/n9_bio.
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
N5 = HOME / 'n5_fix'
N6 = HOME / 'n6_mix'
N8 = HOME / 'n8_nudge'
N9 = HOME / 'n9_bio'
BIOIN = P / 'WORK/D0_NPZD_R1/inputs_nest_2024-07'
RST = BIOIN / 'croco_rst_npzd_start_2024-07.nc'
BRY = BIOIN / 'croco_bry_npzd_Y2024M07.nc'
PY = P / 'ENVS/croco_pyenv/bin/python'
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n5_fix as n5  # noqa: E402
import n6_mix as n6  # noqa: E402

BIO = ['NO3', 'CHLA', 'PHYTO', 'ZOO', 'DET', 'O2']
PHYS = ['zeta', 'u', 'v', 'temp', 'salt']

BUILD = r'''#!/bin/bash
#SBATCH --job-name=ONEST_n9build
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --export=NONE
#SBATCH --output=@N9@/logs/%x_%j.out
#SBATCH --error=@N9@/logs/%x_%j.err
# AGRIF NPZD executable: the N6 UV_VIS2 4x24 source plus the D0 NPZD G3k biology (cppdefs and three source edits,
# the Python blocks below copied verbatim from croco-biogeochemical-coupling ibex/g3k/g3k_build.slurm).
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1
S=@SRC@
B=@N9@/build/$SLURM_JOB_ID
test ! -e $B
mkdir -p $B/EVIDENCE
cp -a $S/SOURCE $B/SOURCE
chmod -R u+w $B/SOURCE
O=$B/SOURCE/OCEAN

python3 - $O/cppdefs.h <<'EOF'
import re, sys
p = sys.argv[1]
L = open(p).read().split('\n')
start = [i for i, l in enumerate(L) if re.match(r'^#(el)?if\s+defined\s+REGIONAL\b', l)]
assert len(start) == 1, f'REGIONAL block starts found: {start}'
s = start[0]
e = next((i for i in range(s + 1, len(L)) if re.match(r'^#(elif|else|endif)\b', L[i])), len(L))
print(f'REGIONAL block: lines {s + 1}-{e}')

def setkey(name, on, indent):
    hits = [i for i in range(s, e) if re.match(rf'^#\s*(define|undef)\s+{name}\b', L[i])]
    assert len(hits) == 1, f'{name}: {len(hits)} define/undef lines in REGIONAL block'
    i = hits[0]
    new = f"#{' ' * indent}{'define' if on else 'undef '} {name}"
    if re.match(rf'^#\s*{"define" if on else "undef"}\s+{name}\b', L[i]):
        print(f'line {i + 1}: {name} already {"on" if on else "off"}: {L[i].strip()}')
    else:
        print(f'line {i + 1}: {L[i].strip()!r} -> {new.strip()!r}')
        L[i] = new

setkey('BIOLOGY', True, 1)
setkey('BIO_NChlPZD', True, 2)
setkey('BIO_BioEBUS', False, 2)
setkey('BIO_N2ChlPZD2', False, 2)
setkey('PISCES', False, 2)
ox = [i for i in range(s, e) if re.match(r'^#\s*define\s+OXYGEN\b', L[i])]
assert ox, 'No "#define OXYGEN" in the REGIONAL block (expected under "ifdef BIO_NChlPZD")'
print(f'OXYGEN define at line {ox[0] + 1}')
open(p, 'w').write('\n'.join(L))
EOF

python3 - $O/cppdefs_dev.h $O/step3d_t.F <<'FCTEOF'
import re, sys
dev, st = sys.argv[1], sys.argv[2]
s = open(dev).read()
pat = re.compile(r'^#\s*undef\s+TS_VADV_FCT\b.*$', re.M)
hits = pat.findall(s)
assert len(hits) == 1, f'cppdefs_dev.h: {len(hits)} "#undef TS_VADV_FCT" lines'
s = pat.sub('#ifdef BIOLOGY\n# define TS_VADV_FCT  /* D0 NPZD: FCT vertical advection, bio tracers only (step3d_t.F) */'
            '\n#else\n# undef  TS_VADV_FCT\n#endif', s)
open(dev, 'w').write(s)
print('cppdefs_dev.h: TS_VADV_FCT now defined when BIOLOGY is on')
t = open(st).read()
pat = re.compile(r'^(#\s*ifdef\s+TS_VADV_FCT[ \t]*\n)(#\s*include\s+"FCT\.h"[ \t]*\n)(#\s*endif[^\n]*\n)', re.M)
hits = pat.findall(t)
assert len(hits) == 1, f'step3d_t.F: {len(hits)} FCT include blocks'
# FCT.h still calls the vertical velocity W, but CROCO 2.1.3 names it We (compile error #6404 in G3g job 56864015).
# Take the name from the routine that builds the regular vertical tracer flux, and map W to it around the include.
cv = open(st.replace('step3d_t.F', 'compute_vert_tracer_fluxes.h')).read()
o3 = open(st.replace('step3d_t.F', 'ocean3d.h')).read()
names = sorted(set(re.findall(r'\b(We|Wi|W)\s*\(\s*i\s*,\s*j\s*,\s*k\s*\)', cv)))
print(f'vertical velocity names in compute_vert_tracer_fluxes.h: {names}')
assert 'We' in names and re.search(r'\bWe\s*\(', o3), 'expected We in compute_vert_tracer_fluxes.h and ocean3d.h'
assert not re.search(r'^\s+real\s+W\s*\(', o3, re.M), 'ocean3d.h declares W: FCT.h should compile as is'
t = pat.sub(lambda m: m.group(1) + '          if (itrc.gt.isalt) then\n#   define W We\n' + m.group(2)
            + '#   undef W\n          endif\n' + m.group(3), t)
open(st, 'w').write(t)
print('step3d_t.F: FCT.h applied only for itrc > isalt, with W mapped to We')
fh = st.replace('step3d_t.F', 'FCT.h')
u = open(fh).read()
for a, b, n in (('Qpos/Ppos', 'Qpos/max(Ppos,epsil)', 1), ('Qneg/Pneg', 'Qneg/max(Pneg,epsil)', 2)):
    assert u.count(a) == n, f'FCT.h: {u.count(a)} "{a}", expected {n}'
    u = u.replace(a, b)
assert re.search(r'parameter\s*\(\s*epsil\s*=', t), 'step3d_t.F has no epsil parameter'
assert max(len(x) for x in u.splitlines() if 'epsil' in x) <= 72, 'FCT.h: guarded line over 72 columns'
open(fh, 'w').write(u)
print('FCT.h: limiter divisions guarded with max(P,epsil)')
ps = st.replace('step3d_t.F', 'pre_step3d.F')
v = open(ps).read()
anchor = '#  include "compute_vert_tracer_fluxes.h"\n#  undef PREDICTOR\n'
assert v.count(anchor) == 1, f'pre_step3d.F: {v.count(anchor)} predictor flux includes'
assert 'nadv' in open(st.replace('step3d_t.F', 'compute_vert_tracer_fluxes.h')).read()
up = ('#  ifdef TS_VADV_FCT\n'
      '! D0 NPZD: bio tracers, upwind vertical flux in the predictor\n'
      '          if (itrc.gt.isalt) then\n'
      '            do k=1,N-1\n'
      '              do i=Istr,Iend\n'
      '                FC(i,k)=max(We(i,j,k),0.)*t(i,j,k,nadv,itrc)\n'
      '     &                 +min(We(i,j,k),0.)*t(i,j,k+1,nadv,itrc)\n'
      '              enddo\n'
      '            enddo\n'
      '          endif\n'
      '#  endif\n')
assert max(len(x) for x in up.splitlines()) <= 72
v = v.replace(anchor, anchor + up)
open(ps, 'w').write(v)
print('pre_step3d.F: predictor vertical flux is upwind for itrc > isalt')
t = open(st).read()
dec = '      real tmax,tmin,Ppos,Qpos,Pneg,Qneg,lmdmax\n'
assert t.count(dec) == 1, f'step3d_t.F: {t.count(dec)} FCT declaration lines'
t = t.replace(dec, '      real tmax,tmin,Ppos,Qpos,Pneg,Qneg,lmdmax,bneg,bpos\n')
pe = re.compile(r'(#\s*endif\s*/\*\s*CONST_TRACERS\s*\*/[ \t]*\n(?:[ \t]*\n)*)([ \t]+enddo[ \t]+!\s*<--\s*itrc)')
assert len(pe.findall(t)) == 1, f'step3d_t.F: {len(pe.findall(t))} end-of-tracer-loop anchors'
fix = ('#  ifdef TS_VADV_FCT\n'
       '! D0 NPZD: column-conserving positivity fix, bio tracers only\n'
       '          if (itrc.gt.isalt) then\n'
       '            do i=Istr,Iend\n'
       '              bneg=0.\n'
       '              bpos=0.\n'
       '              do k=1,N\n'
       '                if (t(i,j,k,nnew,itrc).lt.0.) then\n'
       '                  bneg=bneg-Hz(i,j,k)*t(i,j,k,nnew,itrc)\n'
       '                  t(i,j,k,nnew,itrc)=0.\n'
       '                else\n'
       '                  bpos=bpos+Hz(i,j,k)*t(i,j,k,nnew,itrc)\n'
       '                endif\n'
       '              enddo\n'
       '              if (bneg.gt.0. .and. bpos.gt.bneg) then\n'
       '                do k=1,N\n'
       '                  t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)\n'
       '     &                              *(1.-bneg/bpos)\n'
       '                enddo\n'
       '              endif\n'
       '            enddo\n'
       '          endif\n'
       '#  endif\n')
assert max(len(x) for x in fix.splitlines() if not x.startswith('!')) <= 72
t = pe.sub(lambda m: m.group(1) + fix + m.group(2), t)
open(st, 'w').write(t)
print('step3d_t.F: column-conserving positivity fix for itrc > isalt at the end of the tracer loop')
FCTEOF
c=$(grep -c "$S" $O/jobcomp || true)
sed -i "s|$S|$B|g" $O/jobcomp
echo "jobcomp_paths_redirected=$c"; test $c -ge 4
echo "-- source differences from the N6 build (must be FCT.h, cppdefs.h, cppdefs_dev.h, jobcomp, pre_step3d.F, step3d_t.F):"
diff -rq $S/SOURCE $B/SOURCE | tee $B/EVIDENCE/source_diff_files.txt || true
test "$(diff -rq $S/SOURCE $B/SOURCE | awk '{print $2}' | xargs -n1 basename | sort | tr '\n' ' ')" = "FCT.h cppdefs.h cppdefs_dev.h jobcomp pre_step3d.F step3d_t.F "
diff $S/SOURCE/OCEAN/cppdefs.h $O/cppdefs.h || true
module purge
module load @MODULES@
cd $O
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
comm -13 $S/EVIDENCE/compiled_cpp_macros.txt $B/EVIDENCE/compiled_cpp_macros.txt > $B/EVIDENCE/macros_added.txt
comm -23 $S/EVIDENCE/compiled_cpp_macros.txt $B/EVIDENCE/compiled_cpp_macros.txt > $B/EVIDENCE/macros_removed.txt
echo "-- compiled keys added vs N6:"; cat $B/EVIDENCE/macros_added.txt
echo "-- compiled keys removed vs N6:"; cat $B/EVIDENCE/macros_removed.txt
for k in BIOLOGY BIO_NChlPZD OXYGEN TS_VADV_FCT AGRIF UV_VIS2; do
  grep -q "^#define $k " $B/EVIDENCE/compiled_cpp_macros.txt || { echo "STOP: $k not compiled in"; exit 1; }
done
ALLOWED=" BIOLOGY BIO_NChlPZD OXYGEN TS_VADV_FCT BIO_HADV_WENO5 THREE_GHOST_POINTS THREE_GHOST_POINTS_TS GLOBAL_1D_ARRAYETA GLOBAL_1D_ARRAYXI GLOBAL_2D_ARRAY START_1D_ARRAYETA START_1D_ARRAYXI START_2D_ARRAY NTRA_T3DMIX "
bad=$(cat $B/EVIDENCE/macros_added.txt $B/EVIDENCE/macros_removed.txt | awk '{print $2}' | sort -u | while read k; do case "$ALLOWED" in *" $k "*) ;; *) echo "$k";; esac; done)
if [ -n "$bad" ]; then echo "STOP: compiled-key changes outside the D0 NPZD set: $bad"; exit 1; fi
echo "compiled-key changes are all in the D0 NPZD set"
echo "-- FCT in the compiled step3d_t (must show the bio-only guard):"
S3=$B/COMPILE/step3d_t_.f; [ -f "$S3" ] || S3=$B/COMPILE/step3d_t.f   # jobcomp writes step3d_t_.f
[ -f "$S3" ] || { echo "STOP: no compiled step3d_t in $B/COMPILE"; ls $B/COMPILE | grep -i step3d; exit 1; }
echo "compiled step3d_t source: $S3"
grep -n -i -A3 "itrc.gt.isalt" $S3 | head -10 || true
n_fct=$(grep -c -i "Ppos" $S3 || true); n_we=$(grep -c -i "cff\*We(i,j,k)" $S3 || true)
echo "FCT limiter lines: $n_fct; FCT lines using We: $n_we"
test "${n_fct:-0}" -ge 1 -a "${n_we:-0}" -ge 1 || { echo "STOP: FCT code not compiled in"; exit 1; }
n_gp=$(grep -c -i "max(Ppos,epsil)" $S3 || true); n_gn=$(grep -c -i "max(Pneg,epsil)" $S3 || true)
n_raw=$(grep -c -i -E "Qpos/Ppos|Qneg/Pneg" $S3 || true)
echo "guarded divisions: Ppos $n_gp, Pneg $n_gn; unguarded left: $n_raw"
test "${n_gp:-0}" -ge 1 -a "${n_gn:-0}" -ge 2 -a "${n_raw:-0}" -eq 0 || { echo "STOP: FCT division guard not compiled in"; exit 1; }
# (mpc rewrites 0. as 0.D0 in the compiled file, so the check matches "max(We(i,j,k),0")
P3=$B/COMPILE/pre_step3d_.f; [ -f "$P3" ] || P3=$B/COMPILE/pre_step3d.f
[ -f "$P3" ] || { echo "STOP: no compiled pre_step3d in $B/COMPILE"; exit 1; }
grep -n -i -B1 -A4 "max(We(i,j,k),0" $P3 | head -8 || true
n_up=$(grep -c -i "max(We(i,j,k),0" $P3 || true); n_ga=$(grep -c -i "itrc.gt.isalt" $P3 || true)
echo "predictor upwind lines: $n_up; bio-only guards: $n_ga"
test "${n_up:-0}" -ge 1 -a "${n_ga:-0}" -ge 1 || { echo "STOP: predictor upwind not compiled in"; exit 1; }
grep -n -i -B2 -A6 "bneg=0" $S3 | head -12 || true
n_fix=$(grep -c -i "bneg" $S3 || true); echo "positivity fix lines using bneg: $n_fix"
test "${n_fix:-0}" -ge 5 || { echo "STOP: positivity fix not compiled in"; exit 1; }
ldd $B/croco > $B/EVIDENCE/executable_ldd.txt
! grep -q 'not found' $B/EVIDENCE/executable_ldd.txt
chmod 0555 $B/croco
echo $B/croco > @N9@/build/EXE
echo "BUILD_OK exe=$B/croco sha=$(sha256sum $B/croco | cut -c1-16)"
'''

INPUTS = r'''#!/bin/bash
#SBATCH --job-name=ONEST_n9inputs
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=@N9@/logs/%x_%j.out
#SBATCH --error=@N9@/logs/%x_%j.err
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
module purge
module load @MODULES@
"@PY@" -B @ME@ inputs
'''


def n8_nudge_run():
    return N8 / 'runs/nudge' / json.loads((N8 / 'jobs.json').read_text())['nudge']


# ---------------------------------------------------------------- child bio initial values
def bio_ini(rst, g0, child, base, out):
    """Copy the child's physics initial file and add the bio tracers interpolated from the D0 bio start file."""
    from netCDF4 import Dataset
    shutil.copyfile(base, out)
    with Dataset(rst) as d:
        s = n3.scoord(d)
        zeta = np.ma.filled(d['zeta'][0], 0.).astype('f8')
        f = {k: np.ma.filled(d[k][0], 0.).astype('f8') for k in BIO}
    wr = g0['mask_rho'] > 0
    ax = (g0['lon_rho'][0], g0['lat_rho'][:, 0])
    pts = (child['lon_rho'], child['lat_rho'])
    zeta = n3.filled(zeta, wr)
    zpar = n3.hinterp(n3.zlev(g0['h'], zeta, s['sc_r'], s['Cs_r'], s), *ax, *pts)
    zc = n3.hinterp(zeta, *ax, *pts)
    zch = n3.zlev(child['h'], zc, s['sc_r'], s['Cs_r'], s)
    m = child['mask_rho'] > 0
    rep = {}
    with Dataset(out, 'a') as o:
        for k in BIO:
            a = n3.vinterp(zch, zpar, n3.hinterp(n3.filled(f[k], wr), *ax, *pts))
            a = np.maximum(a, 0.)
            v = o.createVariable(k, 'f8', ('time', 's_rho', 'eta_rho', 'xi_rho'))
            v[0] = a
            rep[k] = [round(float(a[:, m].min()), 4), round(float(a[:, m].mean()), 4), round(float(a[:, m].max()), 4),
                      int((~np.isfinite(a)).sum())]
        o.setncattr('online_nest_n9', f'bio tracers {BIO} interpolated from {rst} record 1')
    print(f'{out.name}: bio min / mean / max / non-finite {json.dumps(rep)}', flush=True)
    return rep


def inputs():
    c = N9 / 'inputs' / 'CROCO_FILES'
    n3.req(not c.exists(), f'{c} exists')
    c.mkdir(parents=True)
    src = Path((N5 / 'cfg/blendsm/GRIDS').read_text().strip())
    g0 = n3.grid(n3.SET / 'croco_grd.nc')
    for s in ('.1', '.2'):
        (c / f'croco_grd.nc{s}').symlink_to(src / f'croco_grd.nc{s}')
    rep = {k: bio_ini(RST, g0, n3.grid(src / f'croco_grd.nc.{k}'), src / f'croco_ini.nc.{k}', c / f'croco_ini.nc.{k}') for k in (1, 2)}
    (N9 / 'inputs' / 'report.json').write_text(json.dumps(rep, indent=1))
    print('INPUTS_OK', flush=True)


# ---------------------------------------------------------------- config
def configs():
    src = N8 / 'cfg' / 'nudge'
    d = N9 / 'cfg' / 'bio'
    d.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src / 'AGRIF_FixedGrids.in', d / 'AGRIF_FixedGrids.in')
    (d / 'GRIDS').write_text(str(N9 / 'inputs' / 'CROCO_FILES'))
    (d / 'EXEFILE').write_text(str(N9 / 'build' / 'EXE'))
    for k, sfx in ((0, ''), (1, '.1'), (2, '.2')):
        text = (src / f'croco.in{sfx}').read_text()
        lines = text.split('\n')
        if k == 0:
            o1 = n3.block(lines, 'initial:', ['1', str(RST)])
            o2 = n3.block(lines, 'boundary:', [str(BRY)])
            print(f'D0: initial {" | ".join(o1)} -> 1 | {RST}; boundary {o2[0]} -> {BRY}', flush=True)
        (d / f'croco.in{sfx}').write_text('\n'.join(lines))
        for h in ('biology:', 'primary_history_fields:'):
            i = [j for j, x in enumerate(lines) if x.startswith(h)]
            if i:
                print(f'D{k} {h} ' + ' | '.join(x.strip() for x in lines[i[0]:i[0] + 3]), flush=True)
            else:
                print(f'D{k} no "{h}" block', flush=True)


# ---------------------------------------------------------------- after the run
def bio_check(rd):
    """Per grid and record: min, negatives below -1e-3 and non-finite values of each bio tracer (wet cells)."""
    from netCDF4 import Dataset
    rd = Path(rd)
    ok = True
    for k, sfx in ((0, ''), (1, '.1'), (2, '.2')):
        f = rd / f'croco_his.nc{sfx}'
        if not f.exists():
            print(f'D{k}: no history'); ok = False; continue
        m = n3.grid(rd / 'CROCO_FILES' / f'croco_grd.nc{sfx}')['mask_rho']
        with Dataset(f) as d:
            n = d.dimensions['time'].size
            print(f'--- D{k} bio tracers: record (every 3 h): min, cells < -1e-3, non-finite; last record mean')
            for t in BIO:
                if t not in d.variables:
                    print(f'  {t}: not in history'); ok = False; continue
                row = []
                for r in range(n):
                    a = np.ma.filled(d[t][r], np.nan).astype('f8')
                    w = a[:, m > 0]
                    nf = int((~np.isfinite(w)).sum()); mn = float(np.nanmin(w)); ng = int((w < -1e-3).sum())
                    ok &= nf == 0 and mn > -1e-3
                    row.append((mn, ng, nf))
                    last = float(np.nanmean(w))
                worst = min(row)
                print(f'  {t:6s} worst min {worst[0]:+.3e}; any < -1e-3: {sum(x[1] for x in row)}; non-finite: {sum(x[2] for x in row)}; '
                      f'last mean {last:.4g}; mins by record ' + ' '.join(f'{x[0]:+.1e}' for x in row[::4]), flush=True)
    print('BIO_OK' if ok else 'BIO_PROBLEM', flush=True)


def phys_vs_n8(rd):
    """Largest |difference| of the physics fields against N8 nudge, per grid, over all records both have."""
    from netCDF4 import Dataset
    rd, ref = Path(rd), n8_nudge_run()
    same = True
    for k, sfx in ((0, ''), (1, '.1'), (2, '.2')):
        a, b = rd / f'croco_his.nc{sfx}', ref / f'croco_his.nc{sfx}'
        if not (a.exists() and b.exists()):
            print(f'D{k}: history missing'); same = False; continue
        with Dataset(a) as da, Dataset(b) as db:
            n = min(da.dimensions['time'].size, db.dimensions['time'].size)
            out = []
            for v in PHYS:
                mx = max(float(np.nanmax(np.abs(np.ma.filled(da[v][r], 0.) - np.ma.filled(db[v][r], 0.)))) for r in range(n))
                out.append(f'{v} {mx:.2e}'); same &= mx == 0
            print(f'D{k} physics vs N8 nudge, max |diff| over {n} records: ' + ', '.join(out), flush=True)
    print('PHYSICS_IDENTICAL' if same else 'PHYSICS_DIFFERS (see sizes above)', flush=True)


def check(rd):
    n5.check(rd)
    for f in (bio_check, phys_vs_n8):
        try:
            f(rd)
        except Exception as e:
            print(f'{f.__name__} failed:', repr(e))


# ---------------------------------------------------------------- queue
def submit():
    js = N9 / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    for f in (BIOIN / 'INPUTS_OK', RST, BRY):
        n3.req(f.exists(), f'{f} not there yet: the NPZD work makes it (D0 bio start and boundary for July 2024)')
    from netCDF4 import Dataset
    with Dataset(RST) as d:
        miss = [k for k in BIO + PHYS if k not in d.variables]
        n3.req(not miss, f'{RST} lacks {miss}')
        print(f'D0 bio start: {d.dimensions["time"].size} record(s); ' + ', '.join(
            f'{k} {float(np.nanmin(np.ma.filled(d[k][0], np.nan))):.3g}..{float(np.nanmax(np.ma.filled(d[k][0], np.nan))):.3g}' for k in BIO), flush=True)
    # the D0 start N8 actually used (its croco.in), not whichever nb32 run is newest now
    nrrec, ref = n3.initial_of((N8 / 'cfg/nudge/croco.in').read_text())
    with Dataset(RST) as d, Dataset(ref) as r:
        diff = max(float(np.abs(np.ma.filled(d[k][0], 0.) - np.ma.filled(r[k][nrrec - 1], 0.)).max()) for k in PHYS)
        tv = 'scrum_time' if 'scrum_time' in d.variables else 'time'
        print(f'D0 bio start vs the nb32 restart N8 used ({ref} record {nrrec}): physics max |diff| {diff:.2e}; '
              f'time {float(d[tv][0]):.0f} vs {float(r[tv][nrrec - 1]):.0f} s', flush=True)
    n3.req(diff == 0, f'the D0 bio start is not the restart N8 started from ({ref} record {nrrec}): ask the NPZD work '
                      f'for a start file pinned to that file and record')
    with Dataset(BRY) as d:
        bb = sorted(v for v in d.variables if any(v.startswith(k + '_') for k in BIO))
        print(f'D0 bio boundary: {len(bb)} bio variables, e.g. {bb[:4]}', flush=True)
        n3.req(bb, f'{BRY} has no bio boundary variables')
    src = Path(Path((N6 / 'build/EXE').read_text().strip()).parent)
    n3.req((src / 'SOURCE/OCEAN/jobcomp').exists() and (src / 'EVIDENCE/compiled_cpp_macros.txt').exists(), f'{src} incomplete')
    for d in ('logs', 'build'):
        (N9 / d).mkdir(parents=True, exist_ok=True)
    configs()
    me = HOME / 'n9_bio.py'
    shutil.copyfile(Path(__file__).resolve(), me)
    run = (n6.RUN.replace('@N6@', '@N9@').replace('--time=05:00:00', '--time=10:00:00')
           .replace('One N6 run: 1 model day', 'The N9 run: 3 model days with NPZD'))

    def render(t):
        return (t.replace('@N9@', str(N9)).replace('@N3@', str(N3)).replace('@NB@', str(n3.nb32_run())).replace('@SRC@', str(src))
                .replace('@MODULES@', MODULES).replace('@PY@', str(PY)).replace('@ME@', str(me)))
    for name, t in (('build.slurm', BUILD), ('inputs.slurm', INPUTS), ('run.slurm', run)):
        (N9 / name).write_text(render(t))
        r = subprocess.run(['bash', '-n', str(N9 / name)], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'{name}: {r.stderr}')
        n3.req('@' not in (N9 / name).read_text(), f'{name}: unreplaced placeholder')

    def sb(*a):
        r = subprocess.run(['sbatch', '--parsable', *a], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'sbatch {a}: {r.stderr}')
        return r.stdout.strip().split(';')[0]
    jb = sb(str(N9 / 'build.slurm'))
    ji = sb(str(N9 / 'inputs.slurm'))
    jr = sb('--job-name=ONEST_n9bio', f'--dependency=afterok:{jb}:{ji}', str(N9 / 'run.slurm'), 'bio')
    jobs = {'build': jb, 'inputs': ji, 'bio': jr}
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', ' '.join(f'{k} {v}' for k, v in jobs.items()), '(build about 5 min, inputs about 10 min, run 3 model days, 4-6 h once started)')


def status():
    js = N9 / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    n3.sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%18,State,Elapsed,ExitCode,NodeList%16')
    n3.sh(f'grep -h -E "BUILD|STOP|compiled|^#define|exit_status|guarded|upwind|positivity|limiter" {N9}/logs/ONEST_n9build_{j["build"]}.out | cut -c1-300; '
          f'tail -n 3 {N9}/logs/ONEST_n9build_{j["build"]}.err', 40)
    n3.sh(f'grep -h -E "bio min|INPUTS_OK|Error|STOP" {N9}/logs/ONEST_n9inputs_{j["inputs"]}.out | cut -c1-500; '
          f'tail -n 3 {N9}/logs/ONEST_n9inputs_{j["inputs"]}.err', 10)
    rd = N9 / 'runs' / 'bio' / j['bio']
    print(f'\n===== bio run (job {j["bio"]}); records every 3 model hours')
    if not (rd / 'EVIDENCE/result.txt').exists():
        print('no result yet')
        if (rd / 'croco.out').exists():
            n3.sh(f'grep -E "^ *[0-9]+ +[0-9]+\\.[0-9]+ +[0-9.E+-]+ +[0-9.E+-]+" {rd}/croco.out | tail -n 2; '
                  f'grep -n -E "BLOW|ERROR|not found|NaN" {rd}/croco.out | head -5; tail -c 400 {rd}/croco.err', 10)
        return
    n3.sh(f'cat {rd}/EVIDENCE/result.txt; grep -h -E "^check|CHECK" {N9}/logs/ONEST_n9bio_{j["bio"]}.out | cut -c1-600')
    n3.sh(f'grep -n -E "BLOW|VMAX|IMAX|NODE|IINT|ERROR" {rd}/croco.out | head -8', 8)
    n3.sh(f'sed -n "/--- hourly currents/,\\$p" {N9}/logs/ONEST_n9bio_{j["bio"]}.out', 80)
    w8 = (n8_nudge_run() / 'EVIDENCE/result.txt').read_text().strip()
    print(f'N8 nudge for the cost comparison: {w8}')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'inputs': inputs, 'status': status}[cmd]()
PYEOF
echo "$(sha256sum ~/n9_bio.py | cut -c1-16) (expected e14de10ebf04042e)"
cd ~ && $PY -B ~/n9_bio.py submit 2>&1 | cut -c1-600
