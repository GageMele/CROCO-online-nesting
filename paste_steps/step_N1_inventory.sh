P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n1_inventory.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N1: read-only inventory.

Prints what an AGRIF build, the three AGRIF grids and the MPI benchmark need from Ibex:
the CROCO source's AGRIF support and rules, croco_pytools' AGRIF zoom, the newest
(remove-restore) bathymetry for each domain, start states and forcing. Writes nothing.

    /ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python -B n1_inventory.py
"""
import glob
import hashlib
import json
import os
import re
import subprocess
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

P = Path('/ibex/project/c2383/CROCO_SETUP')
W = P / 'WORK'
R4 = P / 'BUILDS/CROCO_PARENT_D0/GATE3U_EXACT_RESTART_R4_MPI96_12X8/52219017'
D1BUILD = P / 'BUILDS/CROCO_PARENT_D1/GATE1_GEBCO_MPI96_12X8_R1/52602195'
PREPRO = P / 'TOOLS/CROCO_PARENT_D0/GATE2F_R4_PROJ_RUNTIME/50434771/croco_pytools/prepro'
D1 = W / 'D1_NEWBATHY_R1'
D2 = W / 'D2_ALFAHAL_40M_R1'
GB19 = W / 'D0_GRIDB_2019_R1'


def sh(c, n=40):
    print('$', c, flush=True)
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    out = (r.stdout + r.stderr).rstrip().splitlines()
    print('\n'.join(out[:n]) + (f'\n... ({len(out) - n} more lines)' if len(out) > n else ''), flush=True)


def head(t):
    print(f'\n===== {t}', flush=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def section(fn):
    try:
        fn()
    except Exception as e:  # keep going: this is an inventory
        print(f'!! section failed: {type(e).__name__}: {e}', flush=True)


def grid_summary(g, tag):
    with Dataset(g) as d:
        h, m = np.asarray(d['h'][:]), np.asarray(d['mask_rho'][:])
        lonp, latp = np.asarray(d['lon_psi'][:]), np.asarray(d['lat_psi'][:])
        pm, pn = np.asarray(d['pm'][:]), np.asarray(d['pn'][:])
        print(f'{tag}: {g}\n  sha256 {sha(g)[:16]}  rho {h.shape}  interior {h.shape[1]-2} x {h.shape[0]-2} (xi x eta)')
        print(f'  psi lon {lonp.min():.6f}..{lonp.max():.6f}  lat {latp.min():.6f}..{latp.max():.6f}')
        dl = np.diff(lonp[0]); dp = np.diff(latp[:, 0])
        print(f'  dlon {dl.mean():.9f} (sd {dl.std():.1e})  dlat {dp.mean():.9f} (sd {dp.std():.1e})  dx {np.mean(1/pm):.1f} m  dy {np.mean(1/pn):.1f} m')
        print(f'  wet {int(m.sum())} land {int((m == 0).sum())} ({100*(m == 0).mean():.1f}% land)  h wet min/med/max {h[m > 0].min():.1f}/{np.median(h[m > 0]):.1f}/{h[m > 0].max():.1f}')
        print('  vars', ' '.join(d.variables), '\n  attrs', {a: str(d.getncattr(a))[:80] for a in list(d.ncattrs())[:12]})
        return lonp, latp


def s1():
    head('1. CROCO source used for D0 (R4) and D1: version and AGRIF pieces')
    for B in (R4, D1BUILD):
        S = B / 'SOURCE'
        print(f'--- {S}')
        sh(f'ls {S}; ls {S}/OCEAN | wc -l; ls -d {S}/AGRIF* {S}/*/AGRIF* 2>/dev/null')
        sh(f'cd {S} && (git log -1 --format="%H %cd %s" 2>/dev/null; cat VERSION* version* OCEAN/VERSION* 2>/dev/null | head -5)')
        sh(f'grep -rIl -i "croco v\\|release 1\\.\\|release 2\\.\\|CROCO_VERSION" {S}/OCEAN 2>/dev/null | head -5')
    S = R4 / 'SOURCE'
    O = S / 'OCEAN'
    sh(f'grep -rIh -i -m3 "release\\|version" {O}/croco.in {O}/README* {S}/README* 2>/dev/null | head -8')
    sh(f'grep -n -i "agrif" {O}/jobcomp | head -40', 50)
    sh(f'grep -n -E "^(FC|MPIF90|CPP1|FFLAGS1|LDFLAGS1|NETCDFLIB|NETCDFINC|SOURCE|SCRDIR|RUNDIR|ROOT_DIR|LIBPATH)=" {O}/jobcomp | head -20')
    sh(f'ls {S}/AGRIF 2>/dev/null | head -20; ls {S}/AGRIF/LIB 2>/dev/null | head; ls {S}/AGRIF/conv* 2>/dev/null | head')
    sh(f'find {S} -maxdepth 3 \\( -name "AGRIF_FixedGrids.in*" -o -name "croco.in.1*" -o -name "croco_inter.in*" \\) 2>/dev/null')
    for f in sorted(glob.glob(f'{S}/**/AGRIF_FixedGrids.in*', recursive=True))[:2]:
        print(f'--- {f}'); print(Path(f).read_text()[:600])
    print('--- AGRIF and MPI_NOLAND rules in the definition headers')
    sh(f'grep -n -B1 -A3 -E "NOLAND" {O}/cppdefs.h {O}/cppdefs_dev.h {O}/set_global_definitions.h 2>/dev/null | head -40', 45)
    sh(f'grep -n -E "#\\s*error|incompatib|not (yet )?(compatible|implemented|available)" {O}/cppdefs_dev.h {O}/set_global_definitions.h {O}/set_obc_definitions.h 2>/dev/null | head -40', 45)
    sh(f'grep -n -E "AGRIF" {O}/set_obc_definitions.h {O}/cppdefs_dev.h 2>/dev/null | head -50', 55)
    print('--- MPI decomposition: are uneven tiles allowed (chunk_size / margin)?')
    sh(f'grep -n -i -E "chunk_size|margin_|mod\\s*\\(\\s*LLm|Lmmpi\\s*=|Mmmpi\\s*=" {O}/MPI_Setup.F {O}/param.h 2>/dev/null | head -25')
    sh(f'grep -n -B2 -A12 -E "if *defined *AGRIF" {O}/param.h | head -80', 85)
    print('--- tides in child grids (double-tide check): Agrif guards in the tide code')
    sh(f'grep -n -i -E "agrif" {O}/set_tides.F {O}/get_tides.F {O}/clm_tides.F 2>/dev/null | head -30')
    sh(f'grep -rn -l -E "SSH_TIDES|UV_TIDES" {O}/*.F | head -20')
    print('--- child time step and croco.in.N reading')
    sh(f'grep -n -i -E "agrif|irhot|dt *=|ndtfast" {O}/read_inp.F | head -40', 45)
    print('--- child initial state: interpolated from parent, or read from croco_ini.nc.N?')
    sh(f'grep -n -i -E "Agrif_Root|nrrec|ini" {O}/zoom.F 2>/dev/null | head -25; grep -n -i "agrif" {O}/get_initial.F {O}/init_scalars.F {O}/main.F 2>/dev/null | head -30', 60)
    sh(f'grep -n -i -E "agrif" {O}/get_bry.F {O}/set_bry.F {O}/zetabc.F {O}/sponge* 2>/dev/null | head -20')
    sh(f'grep -rn -i -E "AGRIF_SPONGE|AGRIF_OBC|AGRIF_FLUX|AGRIF_UPDATE|AGRIF_2WAY" {O}/cppdefs*.h {O}/set_*definitions.h 2>/dev/null | head -30')
    sh(f'grep -rn -i -E "online|ERA_ECMWF" {O}/read_inp.F | head -12')
    print('--- R4 compiled macros (compact)')
    mac = R4 / 'EVIDENCE/compiled_cpp_macros.txt'
    if mac.exists():
        L = [x.replace('#define ', '') for x in mac.read_text().splitlines() if x.startswith('#define ') and not re.match(r'#define (_|__|linux|unix)', x)]
        print(f'{len(L)} macros:', ' | '.join(L))
    sh(f'tail -n 25 {O}/cppdefs.h; grep -n -E "LLm0|MMm0|N=|NP_XI|NP_ETA|NNODES" {O}/param.h | head -20')


def s2():
    head('2. croco_pytools: AGRIF zoom support')
    mg = PREPRO / 'make_grid.py'
    print('make_grid.py', mg, sha(mg)[:12] if mg.exists() else 'MISSING')
    sh(f'ls {PREPRO}; ls {PREPRO}/Modules 2>/dev/null | head -40')
    sh(f'grep -rn -i -E "agrif|coef|imin|FixedGrids" {mg} {PREPRO}/Modules/*.py 2>/dev/null | head -60', 65)
    sh(f'ls {PREPRO}/*.ini {PREPRO}/Examples 2>/dev/null | head; grep -l -i agrif {PREPRO}/*.ini {PREPRO}/*/*.ini 2>/dev/null | head')
    for f in sorted(glob.glob(f'{PREPRO}/**/*agrif*.ini', recursive=True))[:2]:
        print(f'--- {f}'); print(Path(f).read_text()[:2500])
    sh(f'grep -n -i -E "agrif|zoom" {PREPRO}/make_ini.py 2>/dev/null | head -20')
    sh(f'cd {PREPRO}/.. && git log -1 --format="%H %cd" 2>/dev/null')


def s3():
    head('3. Newest bathymetry and grids for each domain')
    print('--- D0 accepted grid and grid B (whole Red Sea merged remove-restore)')
    acc = P / 'ACCEPTED/GATE1/50401774/croco_grd.nc'
    if acc.exists():
        grid_summary(acc, 'D0 accepted')
    cands = sorted(glob.glob(str(W / 'REDSEA_BATHY_R1/d0_grid/**/croco_grd*.nc'), recursive=True))
    print('grid files under REDSEA_BATHY_R1/d0_grid:'); [print('  ', c, f'{os.path.getsize(c)/1e6:.1f} MB') for c in cands]
    for f in (GB19 / 'start/start_report.json', W / 'D0_REDSEA_BATHY_RUNS_R1/remap/remap_report.json'):
        if f.exists():
            t = f.read_text()
            print(f'--- grid paths named in {f}:', sorted(set(re.findall(r'"([^"]*croco_grd[^"]*\.nc)"', t)))[:6])
    gB = [c for c in cands if 'merged' in Path(c).name and 'taper25' not in c]
    if gB:
        lonp, latp = grid_summary(gB[-1], 'D0 grid B')
        ex = 35.2 + 0.009635416666666662 * np.arange(577); ey = 20.0 + 0.008928571428571428 * np.arange(449)
        print('  D0 grid B psi lattice vs the planned one: max |dlon| %.2e  max |dlat| %.2e' % (
            np.abs(lonp - ex[None, :]).max(), np.abs(latp - ey[:, None]).max()))
    print('--- D1 merged reef bathymetry (remove-restore, gap-filled, 37 m, padded with GEBCO)')
    t = D1 / 'topo_newbathy_merged.nc'
    if t.exists():
        with Dataset(t) as d:
            print(f'  {t} sha {sha(t)[:12]} dims', {k: len(v) for k, v in d.dimensions.items()}, 'vars', list(d.variables))
            for k in d.variables:
                if k.lower().startswith('lon') or k.lower().startswith('lat'):
                    a = np.asarray(d[k][:]); print(f'  {k} {a.min():.5f}..{a.max():.5f} step {np.diff(a).mean():.7f}')
    sh(f'ls -la {D1}/B_newbathy {D1}/B_newbathy/CROCO_FILES 2>&1 | head -20')
    gi = D1 / 'B_newbathy/grid.ini'
    print(f'--- {gi}'); print(gi.read_text() if gi.exists() else 'MISSING')
    d1g = D1 / 'B_newbathy/CROCO_FILES/croco_grd_kaust_d1_newbathy_zoom_offline.nc'
    if d1g.exists():
        grid_summary(d1g, 'D1 grid B (offline)')
    sh(f'find {P}/DATA {D1} -maxdepth 4 \\( -iname "*remove_restore*" -o -iname "*gapfilled*.tif" \\) 2>/dev/null | head -10')
    for c in ('h2', 'h5'):
        g = D2 / f'grid/{c}/croco_grd_d2_{c}.nc'
        if g.exists():
            grid_summary(g, f'D2 {c} (offline)')


def s4():
    head('4. Start states and forcing (grid B chains, D1/D2 July 2022)')
    sh(f'ls {GB19} | head -30; ls {GB19}/start 2>/dev/null | head')
    sh(f'find {GB19} -maxdepth 3 -name "QC_OK*" -o -maxdepth 3 -name "result.json" 2>/dev/null | sort | tail -5')
    sh(f'ls -d {GB19}/*/20[12]?-?? {GB19}/runs/*/20[12]?-?? 2>/dev/null | tail -8')
    sh(f'squeue --me -h -o "%j %T %M" | grep -E "S5L|S5G|S5H" | head -8')
    ij = sorted(glob.glob(str(GB19 / '**/inputs.json'), recursive=True))
    print('gb19 inputs.json files', len(ij), ij[:2])
    if ij:
        t = json.loads(Path(ij[0]).read_text())
        print(json.dumps(t, indent=0)[:1500])
    cis = sorted(glob.glob(str(GB19 / '**/croco.in'), recursive=True))
    print('gb19 croco.in files', len(cis))
    if cis:
        print(f'--- {cis[-1]}'); print(Path(cis[-1]).read_text()[:7000])
    sh(f'ls {P}/DATA/CROCO_PARENT_D0_FORCING 2>/dev/null; ls {P}/DATA/CROCO_PARENT_D0_FORCING/GLORYS 2>/dev/null | tail -12')
    sh(f'find {P}/DATA/CROCO_PARENT_D0_FORCING -maxdepth 6 \\( -name "*2022*07*" -o -name "*Y2022M07*" -o -name "*Y2022M7*" \\) 2>/dev/null | head -20')
    sh(f'ls {D2}/ibc {D2}/ibc/h2/products/G 2>/dev/null | head -20')
    js = D1 / 'PROD_R1/Y2021/2022-07/run.json'
    if js.exists():
        rd = Path(json.loads(js.read_text())['run'])
        print('D1 July 2022 run folder', rd)
        sh(f'ls -la {rd}/CROCO_FILES | head -20; grep -n -A3 -E "^(time_stepping|bulk_forcing|forcing|boundary|sponge|lateral|bottom_drag|nudg)" {rd}/croco.in | head -60', 70)


def s5():
    head('5. Ibex: Turin nodes, my queue, modules, disk')
    sh('sinfo -h -p batch -o "%f|%D|%C|%m" | grep -E "9655" | head')
    sh('squeue --me -h -o "%j %T" | sort | uniq -c | sort -rn | head -15')
    sh('module -t avail 2>&1 | grep -i -E "^(intel|openmpi|netcdf|pnetcdf|xios|hdf5)" | head -20')
    st = os.statvfs(P)
    print('free TB', round(st.f_bavail * st.f_frsize / 1e12, 1))


for s in (s1, s2, s3, s4, s5):
    section(s)
print('\nN1_INVENTORY_DONE')
PYEOF
if ! sha256sum ~/n1_inventory.py | grep -q ^564848f7421cf9cf; then echo 'STOP: the script did not copy cleanly. Paste step N1 again.'
else $PY -B ~/n1_inventory.py 2>&1 | tee ~/n1_inventory_out.txt | cut -c1-240; fi
