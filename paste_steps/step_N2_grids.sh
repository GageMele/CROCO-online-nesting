P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n2_grids.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N2: AGRIF source checks and the D1 and D2 AGRIF grids.

    PY -B n2_grids.py check     login node, read-only: CROCO source answers N1 left open, nb32 start states
    PY -B n2_grids.py submit    queue the grid job (1 core, about 10 min)
    PY -B n2_grids.py grid      (the job) build D1 and D2 with croco_pytools AGRIF zoom, review, AGRIF_FixedGrids.in
    PY -B n2_grids.py status    job state and the review summary

D1: refinement 5 inside D0 grid B, D0 psi cells i 343-415, j 207-303 (360 x 480, ~200 m), reef remove-restore
    bathymetry (topo_newbathy_merged.nc), GSHHG land mask, hmin 5 m, lsmooth rx0 0.195, 20-cell merge to D0.
D2: refinement 5 inside D1, D1 psi cells i 201-253, j 191-273 (260 x 410, ~40 m) around Gage's Al Fahal corners,
    same bathymetry and smoothing, hmin 5 m, land mask from the reef bathymetry (as the offline D2).
Writes only under WORK/ONLINE_NEST_R1.
"""
import configparser
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

P = Path('/ibex/project/c2383/CROCO_SETUP')
W = P / 'WORK'
HOME = W / 'ONLINE_NEST_R1'
GRIDS = HOME / 'grids'
PY = P / 'ENVS/croco_pyenv/bin/python'
PREPRO = P / 'TOOLS/CROCO_PARENT_D0/GATE2F_R4_PROJ_RUNTIME/50434771/croco_pytools/prepro'
R4 = P / 'BUILDS/CROCO_PARENT_D0/GATE3U_EXACT_RESTART_R4_MPI96_12X8/52219017'
O = R4 / 'SOURCE/OCEAN'
D0GRID = W / 'REDSEA_BATHY_R1/d0_grid/B_merged/CROCO_FILES/croco_grd_d0_merged.nc'
D1INI = W / 'D1_NEWBATHY_R1/B_newbathy/grid.ini'
TOPO = W / 'D1_NEWBATHY_R1/topo_newbathy_merged.nc'
NB32 = W / 'D0_NB32_2023_R1'
SHA = {D0GRID: '584e94568b65d35c', TOPO: '745cc5836299', PREPRO / 'make_grid.py': '2f0cfed48fa8'}
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
LEVELS = {  # level: (parent, coef, imin, imax, jmin, jmax, hmin, time refinement, expected interior xi x eta)
    1: ('D0', 5, 343, 415, 207, 303, 5.0, 12, (360, 480)),
    2: ('D1', 5, 201, 253, 191, 273, 5.0, 2, (260, 410)),
}
SITES = {'Al Fahal CR': (38.95, 22.26), 'Al Fahal OW': (38.93, 22.2674)}
LAYOUTS = ['4x12', '6x8', '8x8', '4x16', '12x8', '8x12', '6x16', '4x24', '16x8', '8x16', '12x16', '16x12', '8x24', '24x8']


def req(c, m):
    if not c:
        print('STOP:', m, flush=True)
        sys.exit(2)


def sh(c, n=40):
    print('$', c[:220], flush=True)
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    out = (r.stdout + r.stderr).rstrip().splitlines()
    print('\n'.join(out[:n]) + (f'\n... ({len(out) - n} more lines)' if len(out) > n else ''), flush=True)


def sha(p):
    import hashlib
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def head(t):
    print(f'\n===== {t}', flush=True)


# ---------------------------------------------------------------- check (login node, read-only)
def check():
    head('A. Tides in child grids: is the boundary tide added on AGRIF children?')
    sh(f'grep -n -B2 -A6 -i "agrif" {O}/clm_tides.F | head -40')
    sh(f'grep -n -B3 -A3 -E "call (clm_tides|get_tides|set_tides)" {O}/*.F | head -40')
    sh(f'grep -n -B2 -A4 -i "agrif" {O}/get_tides.F | head -30')
    sh(f'grep -n -i -E "tide|SSH_TIDES|UV_TIDES" {O}/zoom*.F {O}/*agrif*.F 2>/dev/null | head -20')
    head('B. Child initial state: interpolated from the parent or read from a file?')
    sh(f'grep -n -B2 -A6 -E "initzeta|initubar|initu\\b|initt\\b|Agrif_Init_variable" {O}/zoom.F | head -70', 75)
    sh(f'grep -n -i -E "nrrec|get_initial|ana_initial|ldefhis" {O}/zoom.F | head -20')
    head('C. Child time step, child croco.in.N and ONLINE forcing per grid')
    sh(f'grep -n -i -E "irhot|dt *= *|dtfast" {O}/zoom.F {O}/step.F {O}/main.F 2>/dev/null | head -20')
    sh(f'diff {O}/croco.in {O}/croco.in.1 | head -60', 65)
    sh(f'cat {O}/croco_inter.in.1 2>/dev/null | head -20')
    sh(f'grep -n -B2 -A14 "eq.\'online\'" {O}/read_inp.F | head -30')
    sh(f'grep -n -i -E "agrif" {O}/get_bulk*.F {O}/online*.F {O}/bulk_flux.F 2>/dev/null | head -12')
    head('D. Build pieces: AGRIF Makedefs, exact-restart and other keys to drop')
    sh(f'cat {O}/Makedefs.generic.AGRIF 2>/dev/null | grep -v "^#" | grep -v "^$" | head -25')
    sh(f'sed -n 975,1030p {O}/cppdefs_dev.h')
    sh(f'grep -n -E "^#( *)define +(EXACT_RESTART|XIOS|NC4PAR|PARALLEL_FILES|MPI_NOLAND|AUTOTILING|TS_MIX_ISO|SPONGE_GRID|OBC_)" {O}/cppdefs.h | head -30')
    head('E. nb32 (grid B, 32 levels) months and start states')
    sh(f'ls {NB32}; ls {NB32}/runs 2>/dev/null | tail -8; ls {NB32}/nodes 2>/dev/null | tail -6')
    sh(f'squeue --me -h -o "%j %T %M" | grep -E "^S5G" | head -4')
    sh(f'for m in $(ls {NB32}/runs 2>/dev/null | tail -4); do d=$(ls -d {NB32}/runs/$m/*/ | tail -1); '
       f'echo "$m $d"; ls $d | tr "\\n" " "; echo; grep -c "MAIN: DONE" $d/croco.out 2>/dev/null; done', 40)
    head('F. Inputs for the grids')
    for p, s in SHA.items():
        print(p, 'OK' if p.exists() and sha(p).startswith(s) else 'MISMATCH or MISSING')
    print(D1INI, D1INI.exists())
    print('CHECK_DONE')


# ---------------------------------------------------------------- grid job
def rx0(h, m):
    m = m > 0
    a = np.abs(np.diff(h, axis=1)) / (h[:, 1:] + h[:, :-1]); a[~(m[:, 1:] & m[:, :-1])] = 0
    b = np.abs(np.diff(h, axis=0)) / (h[1:] + h[:-1]); b[~(m[1:] & m[:-1])] = 0
    return float(max(a.max(), b.max()))


def read_grid(f):
    from netCDF4 import Dataset
    with Dataset(f) as d:
        g = {k: np.asarray(d[k][:], 'f8') for k in ('lon_rho', 'lat_rho', 'lon_psi', 'lat_psi', 'h', 'mask_rho', 'pm', 'pn')}
    return g


def make_level(lev, parent_file):
    par, coef, i0, i1, j0, j1, hmin, tref, shape = LEVELS[lev]
    gd = GRIDS / f'L{lev}'
    o = gd / 'CROCO_FILES'
    req(not o.exists(), f'{o} exists (move it aside to rebuild)')
    o.mkdir(parents=True)
    base = configparser.ConfigParser(interpolation=None); base.optionxform = str; base.read(D1INI)
    c = configparser.ConfigParser(interpolation=None); c.optionxform = str; c.read_dict(base)
    c['Croco_Files'].update(croco_files_dir=str(o), croco_grd_prefix='croco_grd')
    c['Zoom_Options'].update(is_zoom='True', is_agrif='True', agrif_level=str(lev), parent_grid=str(parent_file))
    c['Grid_Zoom_Params'].update(north_obc='True', south_obc='True', west_obc='True', east_obc='True', merging_area='20')
    c['Grid_Zoom_Agrif'] = dict(coef=str(coef), imin=str(i0), imax=str(i1), jmin=str(j0), jmax=str(j1))
    c['Grid_Smoothing_Params'].update(hmin=str(hmin), hmax='6000.0', rfact='0.195', smooth_meth='lsmooth', interp_rad='2')
    c['Grid_Isolated_Waterbodies'].update(mask_isolated_waterbodies='True', main_water_body_x_idx='10', main_water_body_y_idx='200')
    c['Grid_Input_Files']['topo_file'] = str(TOPO)
    ini = gd / 'grid.ini'
    with open(ini, 'w') as f:
        c.write(f)
    env = dict(os.environ, MPLBACKEND='Agg', OMP_NUM_THREADS='1', PROJ_NETWORK='OFF')
    r = subprocess.run([str(PY), str(PREPRO / 'make_grid.py'), str(ini)], cwd=PREPRO, env=env, capture_output=True, text=True)
    (gd / 'make_grid_stdout.txt').write_text(r.stdout); (gd / 'make_grid_stderr.txt').write_text(r.stderr)
    files = sorted(p.name for p in o.iterdir())
    print(f'L{lev} make_grid rc {r.returncode}; files {files}\n  stdout tail: {r.stdout[-700:]}\n  stderr tail: {r.stderr[-500:]}', flush=True)
    req(r.returncode == 0, f'L{lev} make_grid failed')
    g = [p for p in o.iterdir() if p.name.startswith('croco_grd')]
    req(len(g) == 1, f'L{lev}: expected one grid file, found {files}')
    fx = o / 'AGRIF_FixedGrids.in'
    print(f'  {fx.name}:', fx.read_text() if fx.exists() else 'MISSING', flush=True)
    return g[0], (fx.read_text() if fx.exists() else '')


def align(child, parent, coef):
    """Fractional parent psi index of the child's psi corners, and the spacing ratio."""
    px, py = parent['lon_psi'][0], parent['lat_psi'][:, 0]
    dpx, dpy = px[1] - px[0], py[1] - py[0]
    cx, cy = child['lon_psi'][0], child['lat_psi'][:, 0]
    fi = [(cx[0] - px[0]) / dpx, (cx[-1] - px[0]) / dpx]
    fj = [(cy[0] - py[0]) / dpy, (cy[-1] - py[0]) / dpy]
    ratio = [dpx / (cx[1] - cx[0]), dpy / (cy[1] - cy[0])]
    off = max(abs(v - round(v)) for v in fi + fj)
    return dict(parent_psi_i=[round(v, 4) for v in fi], parent_psi_j=[round(v, 4) for v in fj],
                spacing_ratio=[round(v, 4) for v in ratio], max_offset_from_parent_psi=float(off),
                aligned=bool(off < 1e-3 and all(abs(r - coef) < 1e-3 for r in ratio)))


def interp_parent(parent, key, lon, lat, nearest=False):
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((parent['lat_rho'][:, 0], parent['lon_rho'][0]), parent[key],
                                method='nearest' if nearest else 'linear', bounds_error=False, fill_value=np.nan)
    return f((lat, lon))


def review(name, g, parent, coef, lev):
    h, m = g['h'], g['mask_rho'] > 0
    hp = interp_parent(parent, 'h', g['lon_rho'], g['lat_rho'])
    mp = interp_parent(parent, 'mask_rho', g['lon_rho'], g['lat_rho'], nearest=True) > 0
    edge = np.zeros_like(m); edge[:2] = edge[-2:] = edge[:, :2] = edge[:, -2:] = True
    ring = np.zeros_like(m); ring[:4] = ring[-4:] = ring[:, :4] = ring[:, -4:] = True
    both = m & mp
    r = dict(file=str(g['file']), sha256=sha(g['file'])[:16], interior_xi_eta=[h.shape[1] - 2, h.shape[0] - 2],
             expected=list(LEVELS[lev][8]), dx_m=round(float(np.mean(1 / g['pm'])), 2), dy_m=round(float(np.mean(1 / g['pn'])), 2),
             psi_lon=[round(float(g['lon_psi'].min()), 6), round(float(g['lon_psi'].max()), 6)],
             psi_lat=[round(float(g['lat_psi'].min()), 6), round(float(g['lat_psi'].max()), 6)],
             wet=int(m.sum()), land=int((~m).sum()), land_pct=round(100 * float((~m).mean()), 1),
             h_wet_min_med_max=[round(float(h[m].min()), 2), round(float(np.median(h[m])), 1), round(float(h[m].max()), 1)],
             rx0_wet_max=round(rx0(h, m), 4),
             edge2_minus_parent_h=dict(mean=round(float(np.nanmean((h - hp)[edge & both])), 2), maxabs=round(float(np.nanmax(np.abs(h - hp)[edge & both])), 2)) if (edge & both).any() else None,
             interior_minus_parent_h=dict(mean=round(float(np.nanmean((h - hp)[~edge & both])), 2), p5=round(float(np.nanpercentile((h - hp)[~edge & both], 5)), 1),
                                          p95=round(float(np.nanpercentile((h - hp)[~edge & both], 95)), 1)),
             ring4_wet_where_parent_land=int((ring & m & ~mp).sum()), ring4_land_where_parent_wet=int((ring & ~m & mp).sum()),
             wet_where_parent_land=int((m & ~mp).sum()))
    r.update(align(g, parent, coef))
    for s, (x, y) in SITES.items():
        j, i = np.unravel_index(np.argmin((g['lon_rho'] - x) ** 2 + (g['lat_rho'] - y) ** 2), h.shape)
        if 1 <= i < h.shape[1] - 1 and 1 <= j < h.shape[0] - 1:
            r['site ' + s] = dict(cell=[int(j), int(i)], h=round(float(h[j, i]), 1), mask=int(m[j, i]))
    print(name, json.dumps(r), flush=True)
    return r


def grid():
    from netCDF4 import Dataset
    from scipy.interpolate import RegularGridInterpolator
    for p, s in SHA.items():
        req(sha(p).startswith(s), f'{p} changed since N1')
    GRIDS.mkdir(parents=True, exist_ok=True)
    d0 = read_grid(D0GRID); d0['file'] = D0GRID
    f1, fx1 = make_level(1, D0GRID)
    f2, fx2 = make_level(2, f1)
    # D2 land mask from the reef bathymetry (as the offline D2): reef flats GSHHG calls islands stay wet
    with Dataset(TOPO) as d:
        topo = RegularGridInterpolator((np.asarray(d['lat'][:], 'f8'), np.asarray(d['lon'][:], 'f8')), np.asarray(d['elevation'][:], 'f8'))
    with Dataset(f2, 'a') as d:
        lon, lat = np.asarray(d['lon_rho'][:]), np.asarray(d['lat_rho'][:])
        m0 = np.asarray(d['mask_rho'][:], 'f8'); wet = (topo((lat, lon)) < 0).astype('f8')
        v = d.createVariable('mask_rho_gshhg', 'f8', d['mask_rho'].dimensions); v[:] = m0
        v.long_name = 'make_grid mask from the GSHHG coastline (not used by the model)'
        d['mask_rho'][:] = wet
        d.setncattr('online_nest_mask', 'mask_rho: wet where topo_newbathy_merged.nc is below 0 m (reef bathymetry), not GSHHG')
        print(f'D2 mask: GSHHG land {int((m0 == 0).sum())} cells, reef-bathymetry land {int((wet == 0).sum())}', flush=True)
    d1 = read_grid(f1); d1['file'] = f1
    d2 = read_grid(f2); d2['file'] = f2
    rep = dict(D1=review('D1', d1, d0, 5, 1), D2=review('D2', d2, d1, 5, 2))
    # one folder with the three grids under the names CROCO expects, and the two-level AGRIF_FixedGrids.in
    out = GRIDS / 'SET'
    out.mkdir(exist_ok=True)
    shutil.copyfile(D0GRID, out / 'croco_grd.nc'); shutil.copyfile(f1, out / 'croco_grd.nc.1'); shutil.copyfile(f2, out / 'croco_grd.nc.2')
    lines = []
    for lev, txt in ((1, fx1), (2, fx2)):
        nums = [ln.split() for ln in txt.splitlines() if re.match(r'^\s*\d+(\s+\d+){7}\s*$', ln)]
        req(len(nums) == 1, f'L{lev}: no single 8-number line in the pytools AGRIF_FixedGrids.in')
        a = nums[0]; tref = LEVELS[lev][7]
        req(a[4] == a[5] == '5', f'L{lev}: space refinement {a[4:6]} is not 5')
        lines.append(f'    {a[0]:>4} {a[1]:>4} {a[2]:>4} {a[3]:>4}   5  5  {tref}  {tref}')
        rep[f'D{lev}']['pytools_fixedgrids_line'] = ' '.join(a)
    fx = ('    1\n' + lines[0] + '\n    1\n' + lines[1] + '\n    0\n'
          '# number of children per parent\n# imin imax jmin jmax spacerefx spacerefy timerefx timerefy\n'
          '# [all coordinates are relative to each parent grid!]\n'
          '# D0 > D1 (dt 60 s / 12 = 5 s) > D2 (5 s / 2 = 2.5 s); written by n2_grids.py from the pytools files\n')
    (out / 'AGRIF_FixedGrids.in').write_text(fx)
    print('AGRIF_FixedGrids.in:\n' + fx, flush=True)
    # MPI layouts: tile sizes on each grid (CROCO splits every grid into the same NP_XI x NP_ETA tiles)
    dims = {'D0': (576, 448), 'D1': tuple(rep['D1']['interior_xi_eta']), 'D2': tuple(rep['D2']['interior_xi_eta'])}
    masks = {'D0': d0['mask_rho'][1:-1, 1:-1] > 0, 'D1': d1['mask_rho'][1:-1, 1:-1] > 0, 'D2': d2['mask_rho'][1:-1, 1:-1] > 0}
    rep['layouts'] = {}
    for L in LAYOUTS:
        px, pe = map(int, L.split('x')); row = {}
        for k, (nx, ny) in dims.items():
            cx, cy = -(-nx // px), -(-ny // pe)
            mx, my = (px * cx - nx) // 2, (pe * cy - ny) // 2
            wet = [int(masks[k][max(0, b * cy - my):b * cy - my + cy, max(0, a * cx - mx):a * cx - mx + cx].any())
                   for a in range(px) for b in range(pe)]
            row[k] = f'{cx}x{cy} ({sum(wet)}/{px * pe} tiles with water)'
        rep['layouts'][L] = row
        print(f'layout {L:>6} ({px * pe:>3} ranks): ' + '  '.join(f'{k} {v}' for k, v in row.items()), flush=True)
    (GRIDS / 'grid_review.json').write_text(json.dumps(rep, indent=1))
    plot(d0, d1, d2)
    ok = rep['D1']['aligned'] and rep['D2']['aligned']
    print('GRID_DONE' if ok else 'GRID_DONE_WITH_PROBLEMS (alignment)', GRIDS / 'grid_review.json', GRIDS / 'grid_review.png', flush=True)


def plot(d0, d1, d2):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    def box(ax, g, c):
        x, y = g['lon_psi'], g['lat_psi']
        ax.plot([x.min(), x.max(), x.max(), x.min(), x.min()], [y.min(), y.min(), y.max(), y.max(), y.min()], c, lw=1.2)

    fig, ax = plt.subplots(1, 3, figsize=(21, 8), constrained_layout=True)
    for a, g, t, lim in ((ax[0], d0, 'D0 grid B (1 km)', None), (ax[1], d1, 'D1 AGRIF (200 m)', None), (ax[2], d2, 'D2 AGRIF (40 m)', None)):
        h = np.ma.masked_where(g['mask_rho'] == 0, np.maximum(g['h'], 1))
        im = a.pcolormesh(g['lon_rho'], g['lat_rho'], h, norm=LogNorm(1, 2700), cmap='viridis_r', shading='auto')
        a.set_title(t); a.set_aspect(1 / np.cos(np.radians(22.3)))
    box(ax[0], d1, 'r'); box(ax[0], d2, 'm'); box(ax[1], d2, 'm')
    ax[0].set_xlim(37.8, 39.9); ax[0].set_ylim(21.3, 23.2)
    for a in ax[1:]:
        for s, (x, y) in SITES.items():
            a.plot(x, y, 'k+', ms=9)
    plt.colorbar(im, ax=ax, shrink=.6, label='depth h (m); red = D1, magenta = D2')
    fig.savefig(GRIDS / 'grid_review.png', dpi=90)


# ---------------------------------------------------------------- submit / status
def submit():
    req(not (GRIDS / 'jobs.json').exists(), f'{GRIDS}/jobs.json exists: already submitted (use status)')
    for p, s in SHA.items():
        req(p.exists() and sha(p).startswith(s), f'{p} missing or changed since N1')
    GRIDS.mkdir(parents=True, exist_ok=True)
    me = HOME / 'n2_grids.py'
    shutil.copyfile(Path(__file__).resolve(), me)
    s = GRIDS / 'grid.slurm'
    s.write_text(f'''#!/bin/bash
#SBATCH --job-name=ONEST_grid
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --output={GRIDS}/slurm_%j.out
#SBATCH --error={GRIDS}/slurm_%j.err
set -euo pipefail
umask 007
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
export PROJ_DATA={P}/ENVS/croco_pyenv/lib/python3.11/site-packages/rasterio/proj_data
export PROJ_LIB="$PROJ_DATA" PROJ_NETWORK=OFF
module purge
module load {MODULES}
cd {GRIDS}
"{PY}" -B {me} grid
''')
    r = subprocess.run(['sbatch', '--parsable', str(s)], capture_output=True, text=True)
    req(r.returncode == 0, f'sbatch failed: {r.stderr}')
    jid = r.stdout.strip().split(';')[0]
    (GRIDS / 'jobs.json').write_text(json.dumps({'grid': jid}))
    print('SUBMITTED grid job', jid, '; check with: PY -B ~/n2_grids.py status')


def status():
    j = json.loads((GRIDS / 'jobs.json').read_text()) if (GRIDS / 'jobs.json').exists() else {}
    print('jobs', j)
    if j:
        sh(f'sacct -j {j["grid"]} -X -n -o JobID,JobName%14,State,Elapsed,ExitCode')
        sh(f'tail -n 25 {GRIDS}/slurm_{j["grid"]}.out; tail -n 15 {GRIDS}/slurm_{j["grid"]}.err', 45)
    rv = GRIDS / 'grid_review.json'
    if rv.exists():
        rep = json.loads(rv.read_text())
        for k in ('D1', 'D2'):
            print(k, json.dumps(rep[k]))
        print((GRIDS / 'SET/AGRIF_FixedGrids.in').read_text())
        sh(f'ls -la {GRIDS}/SET')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'check'
    {'check': check, 'submit': submit, 'grid': grid, 'status': status}[cmd]()
PYEOF
if ! sha256sum ~/n2_grids.py | grep -q ^d193bd24a18a9ccd; then echo 'STOP: the script did not copy cleanly. Paste step N2 again.'
else $PY -B ~/n2_grids.py check 2>&1 | tee ~/n2_check_out.txt | cut -c1-240; $PY -B ~/n2_grids.py submit 2>&1 | cut -c1-240; fi
