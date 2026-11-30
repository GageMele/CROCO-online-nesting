P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python; G=$P/WORK/ONLINE_NEST_R1/grids_v2
cat > ~/n2_grids_v2.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N2 v2: rebuild the D1 and D2 AGRIF grids.

    PY -B n2_grids_v2.py submit    queue the grid job (1 core, about 10 min)
    PY -B n2_grids_v2.py grid      (the job) patched croco_pytools AGRIF zoom, review, AGRIF_FixedGrids.in
    PY -B n2_grids_v2.py status    job state and the review summary

What changed from v1 (grids/ is left as it is; v2 writes grids_v2/):
  1. croco_pytools forces a child's hmin to min(parent h) (grid_tools.py: hmin = np.nanmin(prt.h)), which gave
     9.62 m on D1 and D2 instead of 5 m. v2 runs make_grid from a copy of prepro/ whose grid_tools.py takes hmin
     from grid.ini (one line changed; everything else is the pytools code, linked or copied unchanged).
  2. croco_pytools moves a child edge outwards while the parent land mask changes across it (easygrid.AGRIFgrid).
     For D1 that moved D0 psi j 207-303 to 206-307 (360 x 505). v2 asks for 206-307 directly, so the file says
     what is used. Because D1 now starts one D0 cell (5 D1 cells) further south, the v1 D2 indices (relative to
     D1) put D2 1 km south of Gage's box. v2 computes the D2 indices from Gage's corners on the real D1 grid,
     rounding outwards so the whole box is inside D2.
Writes only under WORK/ONLINE_NEST_R1.
"""
import configparser
import json
import math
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
GRIDS = HOME / 'grids_v2'
PATCHED = HOME / 'pytools_hmin/prepro'
PY = P / 'ENVS/croco_pyenv/bin/python'
PREPRO = P / 'TOOLS/CROCO_PARENT_D0/GATE2F_R4_PROJ_RUNTIME/50434771/croco_pytools/prepro'
D0GRID = W / 'REDSEA_BATHY_R1/d0_grid/B_merged/CROCO_FILES/croco_grd_d0_merged.nc'
D1INI = W / 'D1_NEWBATHY_R1/B_newbathy/grid.ini'
TOPO = W / 'D1_NEWBATHY_R1/topo_newbathy_merged.nc'
SHA = {D0GRID: '584e94568b65d35c', TOPO: '745cc5836299', PREPRO / 'make_grid.py': '2f0cfed48fa8'}
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
HMIN = 5.0
GAGE_BOX = (38.892553, 38.991736, 22.190043, 22.336651)  # D2 corners Gage asked for: lon W, lon E, lat S, lat N
D1_IDX = (343, 415, 206, 307)  # D0 psi indices (0-based) pytools settled on in v1
TREF = {1: 12, 2: 2}  # D0 dt 60 s > D1 5 s > D2 2.5 s
SITES = {'Al Fahal CR': (38.95, 22.26), 'Al Fahal OW': (38.93, 22.2674)}
LAYOUTS = ['4x12', '6x8', '8x8', '4x16', '12x8', '8x12', '6x16', '4x24', '16x8', '8x16', '12x16', '16x12', '8x24', '24x8']
PATCH_OLD = 'hmin = np.nanmin(prt.h)'
PATCH_NEW = 'hmin = float(config["Grid_Smoothing_Params"]["hmin"])  # ONLINE_NEST_R1 patch: child hmin from grid.ini'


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


# ---------------------------------------------------------------- patched pytools
def writable(top):
    """Give the user write permission on our own copied folder (not following links into the original)."""
    for d, dirs, files in os.walk(top):
        os.chmod(d, os.stat(d).st_mode | 0o700)
        for f in files:
            q = os.path.join(d, f)
            if not os.path.islink(q):
                os.chmod(q, os.stat(q).st_mode | 0o600)


def patch_pytools():
    """Copy of prepro/: make_grid.py and Modules/ copied (Python puts the real script folder on sys.path),
    everything else linked. One line of Modules/grid_tools.py changed."""
    src = PREPRO / 'Modules/grid_tools.py'
    t = src.read_text()
    n = t.count(PATCH_OLD)
    lines = t.splitlines()
    k = next((i for i, ln in enumerate(lines) if PATCH_OLD in ln), 150)
    print(f'grid_tools.py lines {max(1, k - 13)}-{k + 25} (unpatched):', flush=True)
    for i in range(max(0, k - 14), min(len(lines), k + 25)):
        print(f'{i + 1:5d}  {lines[i]}', flush=True)
    req(n == 1, f'expected one "{PATCH_OLD}" in {src}, found {n}')
    if PATCHED.parent.exists():
        writable(PATCHED.parent)
        shutil.rmtree(PATCHED.parent)
    PATCHED.mkdir(parents=True)
    for p in PREPRO.iterdir():
        if p.name == 'Modules':
            shutil.copytree(p, PATCHED / 'Modules', symlinks=True, ignore=shutil.ignore_patterns('__pycache__'))
        elif p.suffix == '.py':
            shutil.copy2(p, PATCHED / p.name)
        elif p.name != '__pycache__':
            (PATCHED / p.name).symlink_to(p)
    writable(PATCHED)  # the pytools files are read-only for us; copies keep that mode
    g = PATCHED / 'Modules/grid_tools.py'
    g.write_text(t.replace(PATCH_OLD, PATCH_NEW))
    print(f'patched {g}: "{PATCH_OLD}" -> "{PATCH_NEW}"', flush=True)
    return dict(grid_tools_sha_orig=sha(src)[:16], grid_tools_sha_patched=sha(g)[:16])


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
        g['hraw'] = np.asarray(d['hraw'][0] if d['hraw'].ndim == 3 else d['hraw'][:], 'f8') if 'hraw' in d.variables else None
    g['file'] = f
    return g


def make_level(lev, parent_file, idx):
    i0, i1, j0, j1 = idx
    gd = GRIDS / f'L{lev}'
    o = gd / 'CROCO_FILES'
    req(not o.exists(), f'{o} exists (move it aside to rebuild)')
    o.mkdir(parents=True)
    base = configparser.ConfigParser(interpolation=None); base.optionxform = str; base.read(D1INI)
    c = configparser.ConfigParser(interpolation=None); c.optionxform = str; c.read_dict(base)
    c['Croco_Files'].update(croco_files_dir=str(o), croco_grd_prefix='croco_grd')
    c['Zoom_Options'].update(is_zoom='True', is_agrif='True', agrif_level=str(lev), parent_grid=str(parent_file))
    c['Grid_Zoom_Params'].update(north_obc='True', south_obc='True', west_obc='True', east_obc='True', merging_area='20')
    c['Grid_Zoom_Agrif'] = dict(coef='5', imin=str(i0), imax=str(i1), jmin=str(j0), jmax=str(j1))
    c['Grid_Smoothing_Params'].update(hmin=str(HMIN), hmax='6000.0', rfact='0.195', smooth_meth='lsmooth', interp_rad='2')
    c['Grid_Isolated_Waterbodies'].update(mask_isolated_waterbodies='True', main_water_body_x_idx='10', main_water_body_y_idx='200')
    c['Grid_Input_Files']['topo_file'] = str(TOPO)
    ini = gd / 'grid.ini'
    with open(ini, 'w') as f:
        c.write(f)
    env = dict(os.environ, MPLBACKEND='Agg', OMP_NUM_THREADS='1', PROJ_NETWORK='OFF')
    r = subprocess.run([str(PY), '-B', str(PATCHED / 'make_grid.py'), str(ini)], cwd=PATCHED, env=env, capture_output=True, text=True)
    (gd / 'make_grid_stdout.txt').write_text(r.stdout); (gd / 'make_grid_stderr.txt').write_text(r.stderr)
    files = sorted(p.name for p in o.iterdir())
    moved = [ln for ln in r.stdout.splitlines() if 'displacement' in ln]
    print(f'L{lev} asked {idx}; make_grid rc {r.returncode}; files {files}; pytools edge moves: {len(moved)} {sorted(set(moved))}'
          f'\n  stdout tail: {r.stdout[-500:]}\n  stderr tail: {r.stderr[-400:]}', flush=True)
    req(r.returncode == 0, f'L{lev} make_grid failed')
    g = [p for p in o.iterdir() if p.name.startswith('croco_grd')]
    req(len(g) == 1, f'L{lev}: expected one grid file, found {files}')
    fx = o / 'AGRIF_FixedGrids.in'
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


def d2_indices(d1):
    """D1 psi indices (0-based, as pytools takes them) of Gage's box, rounded outwards."""
    px, py = d1['lon_psi'][0], d1['lat_psi'][:, 0]
    fi = np.interp(GAGE_BOX[:2], px, np.arange(px.size))
    fj = np.interp(GAGE_BOX[2:], py, np.arange(py.size))
    idx = (math.floor(fi[0] + 1e-6), math.ceil(fi[1] - 1e-6), math.floor(fj[0] + 1e-6), math.ceil(fj[1] - 1e-6))
    print(f'Gage box on D1 psi: i {fi[0]:.2f}-{fi[1]:.2f}, j {fj[0]:.2f}-{fj[1]:.2f} -> D2 indices {idx} '
          f'({(idx[1] - idx[0]) * 5} x {(idx[3] - idx[2]) * 5})', flush=True)
    return idx


def coverage(g):
    """Metres by which D2 extends beyond Gage's box on each side (negative = part of the box is outside D2)."""
    cl = math.cos(math.radians(22.26))
    x0, x1, y0, y1 = g['lon_psi'].min(), g['lon_psi'].max(), g['lat_psi'].min(), g['lat_psi'].max()
    return dict(west=round((GAGE_BOX[0] - x0) * 111320 * cl), east=round((x1 - GAGE_BOX[1]) * 111320 * cl),
                south=round((GAGE_BOX[2] - y0) * 110760), north=round((y1 - GAGE_BOX[3]) * 110760))


def interp_parent(parent, key, lon, lat, nearest=False):
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((parent['lat_rho'][:, 0], parent['lon_rho'][0]), parent[key],
                                method='nearest' if nearest else 'linear', bounds_error=False, fill_value=np.nan)
    return f((lat, lon))


def review(name, g, parent, coef, expected):
    h, m = g['h'], g['mask_rho'] > 0
    hp = interp_parent(parent, 'h', g['lon_rho'], g['lat_rho'])
    mp = interp_parent(parent, 'mask_rho', g['lon_rho'], g['lat_rho'], nearest=True) > 0
    edge = np.zeros_like(m); edge[:2] = edge[-2:] = edge[:, :2] = edge[:, -2:] = True
    ring = np.zeros_like(m); ring[:4] = ring[-4:] = ring[:, :4] = ring[:, -4:] = True
    both = m & mp
    r = dict(file=str(g['file']), sha256=sha(g['file'])[:16], interior_xi_eta=[h.shape[1] - 2, h.shape[0] - 2],
             expected=list(expected), dx_m=round(float(np.mean(1 / g['pm'])), 2), dy_m=round(float(np.mean(1 / g['pn'])), 2),
             psi_lon=[round(float(g['lon_psi'].min()), 6), round(float(g['lon_psi'].max()), 6)],
             psi_lat=[round(float(g['lat_psi'].min()), 6), round(float(g['lat_psi'].max()), 6)],
             wet=int(m.sum()), land=int((~m).sum()), land_pct=round(100 * float((~m).mean()), 1),
             h_wet_min_med_max=[round(float(h[m].min()), 2), round(float(np.median(h[m])), 1), round(float(h[m].max()), 1)],
             wet_cells_h_below_9p6=int((m & (h < 9.6)).sum()), wet_cells_h_at_hmin=int((m & (h < HMIN + 0.01)).sum()),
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


def fixed_line(lev, txt):
    nums = [ln.split() for ln in txt.splitlines() if re.match(r'^\s*\d+(\s+\d+){7}\s*$', ln)]
    req(len(nums) == 1, f'L{lev}: no single 8-number line in the pytools AGRIF_FixedGrids.in')
    a = nums[0]
    req(a[4] == a[5] == '5', f'L{lev}: space refinement {a[4:6]} is not 5')
    return a, f'    {a[0]:>4} {a[1]:>4} {a[2]:>4} {a[3]:>4}   5  5  {TREF[lev]}  {TREF[lev]}'


def grid():
    from netCDF4 import Dataset
    from scipy.interpolate import RegularGridInterpolator
    for p, s in SHA.items():
        req(sha(p).startswith(s), f'{p} changed since N1')
    GRIDS.mkdir(parents=True, exist_ok=True)
    rep = dict(patch=patch_pytools())
    d0 = read_grid(D0GRID)
    f1, fx1 = make_level(1, D0GRID, D1_IDX)
    d1 = read_grid(f1)
    idx2 = d2_indices(d1)
    f2, fx2 = make_level(2, f1, idx2)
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
    d2 = read_grid(f2)
    rep['D1'] = review('D1', d1, d0, 5, ((D1_IDX[1] - D1_IDX[0]) * 5, (D1_IDX[3] - D1_IDX[2]) * 5))
    rep['D2'] = review('D2', d2, d1, 5, ((idx2[1] - idx2[0]) * 5, (idx2[3] - idx2[2]) * 5))
    rep['D2']['asked_d1_psi_idx'] = list(idx2)
    rep['D2']['margin_beyond_gage_box_m'] = coverage(d2)
    for k, g in (('D1', d1), ('D2', d2)):
        if g['hraw'] is not None and g['hraw'].shape == g['h'].shape:
            m = g['mask_rho'] > 0
            rep[k]['wet_cells_hraw_below_hmin'] = int((m & (g['hraw'] < HMIN)).sum())
    print('D2 margin beyond Gage box (m):', rep['D2']['margin_beyond_gage_box_m'], flush=True)
    # one folder with the three grids under the names CROCO expects, and the two-level AGRIF_FixedGrids.in
    out = GRIDS / 'SET'
    out.mkdir(exist_ok=True)
    shutil.copyfile(D0GRID, out / 'croco_grd.nc'); shutil.copyfile(f1, out / 'croco_grd.nc.1'); shutil.copyfile(f2, out / 'croco_grd.nc.2')
    a1, l1 = fixed_line(1, fx1)
    a2, l2 = fixed_line(2, fx2)
    rep['D1']['pytools_fixedgrids_line'] = ' '.join(a1); rep['D2']['pytools_fixedgrids_line'] = ' '.join(a2)
    fx = ('    1\n' + l1 + '\n    1\n' + l2 + '\n    0\n'
          '# number of children per parent\n# imin imax jmin jmax spacerefx spacerefy timerefx timerefy\n'
          '# [all coordinates are relative to each parent grid!]\n'
          '# D0 > D1 (dt 60 s / 12 = 5 s) > D2 (5 s / 2 = 2.5 s); written by n2_grids_v2.py from the pytools files\n')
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
            row[k] = f'{cx}x{cy} ({sum(wet)}/{px * pe} wet)'
        rep['layouts'][L] = row
    (GRIDS / 'grid_review.json').write_text(json.dumps(rep, indent=1))
    plot(d0, d1, d2)
    ok = rep['D1']['aligned'] and rep['D2']['aligned'] and min(rep['D2']['margin_beyond_gage_box_m'].values()) >= 0
    print('GRID_DONE' if ok else 'GRID_DONE_WITH_PROBLEMS (alignment or D2 box)', GRIDS / 'grid_review.json', flush=True)


def plot(d0, d1, d2):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    def box(ax, g, c):
        x, y = g['lon_psi'], g['lat_psi']
        ax.plot([x.min(), x.max(), x.max(), x.min(), x.min()], [y.min(), y.min(), y.max(), y.max(), y.min()], c, lw=1.2)

    fig, ax = plt.subplots(1, 3, figsize=(21, 8), constrained_layout=True)
    for a, g, t in ((ax[0], d0, 'D0 grid B (1 km)'), (ax[1], d1, 'D1 AGRIF (200 m)'), (ax[2], d2, 'D2 AGRIF (40 m)')):
        h = np.ma.masked_where(g['mask_rho'] == 0, np.maximum(g['h'], 1))
        im = a.pcolormesh(g['lon_rho'], g['lat_rho'], h, norm=LogNorm(1, 2700), cmap='viridis_r', shading='auto')
        a.set_title(t); a.set_aspect(1 / np.cos(np.radians(22.3)))
    box(ax[0], d1, 'r'); box(ax[0], d2, 'm'); box(ax[1], d2, 'm')
    x0, x1, y0, y1 = GAGE_BOX
    for a in ax[1:]:
        a.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], 'w--', lw=1)
        for s, (x, y) in SITES.items():
            a.plot(x, y, 'k+', ms=9)
    ax[0].set_xlim(37.8, 39.9); ax[0].set_ylim(21.3, 23.2)
    plt.colorbar(im, ax=ax, shrink=.6, label='depth h (m); red = D1, magenta = D2, white dashed = requested D2 box')
    fig.savefig(GRIDS / 'grid_review.png', dpi=90)


# ---------------------------------------------------------------- submit / status
def submit():
    js = GRIDS / 'jobs.json'
    if js.exists():  # a failed earlier attempt that built nothing may be retried; anything else is left alone
        old = json.loads(js.read_text())['grid']
        st = subprocess.run(['sacct', '-j', old, '-X', '-n', '-o', 'State'], capture_output=True, text=True).stdout.split()
        req(st and st[0] in ('FAILED', 'CANCELLED', 'TIMEOUT', 'OUT_OF_MEMORY') and not (GRIDS / 'L1').exists(),
            f'{js} exists for job {old} ({st[:1]}): already submitted (use the status step)')
        js.rename(GRIDS / f'jobs_{old}_{st[0].lower()}.json')
        print(f'earlier job {old} {st[0]} before building anything; set aside, resubmitting', flush=True)
    for p, s in SHA.items():
        req(p.exists() and sha(p).startswith(s), f'{p} missing or changed since N1')
    req((PREPRO / 'Modules/grid_tools.py').read_text().count(PATCH_OLD) == 1, 'grid_tools.py does not have the line to patch')
    GRIDS.mkdir(parents=True, exist_ok=True)
    me = HOME / 'n2_grids_v2.py'
    shutil.copyfile(Path(__file__).resolve(), me)
    s = GRIDS / 'grid.slurm'
    s.write_text(f'''#!/bin/bash
#SBATCH --job-name=ONEST_grid2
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
    print('SUBMITTED grid job', jid, '(about 10 min). Then paste step N2e for the result.')


def status():
    j = json.loads((GRIDS / 'jobs.json').read_text()) if (GRIDS / 'jobs.json').exists() else {}
    print('jobs', j)
    if j:
        sh(f'sacct -j {j["grid"]} -X -n -o JobID,JobName%14,State,Elapsed,ExitCode')
        sh(f'grep -E "^ *[0-9]+  |patched|asked|Gage box|D2 mask|margin|STOP|Error|Traceback" {GRIDS}/slurm_{j["grid"]}.out | cut -c1-330', 80)
        sh(f'tail -n 12 {GRIDS}/slurm_{j["grid"]}.err', 12)
    rv = GRIDS / 'grid_review.json'
    if rv.exists():
        rep = json.loads(rv.read_text())
        print('patch', json.dumps(rep['patch']))
        for k in ('D1', 'D2'):
            print(k, json.dumps(rep[k]))
        for L, row in rep['layouts'].items():
            print(f'layout {L:>6}: ' + '  '.join(f'{k} {v}' for k, v in row.items()))
        print((GRIDS / 'SET/AGRIF_FixedGrids.in').read_text())
        sh(f'ls -la {GRIDS}/SET; tail -n 1 {GRIDS}/slurm_{j.get("grid", "x")}.out')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    {'submit': submit, 'grid': grid, 'status': status}[cmd]()
PYEOF
if ! sha256sum ~/n2_grids_v2.py | grep -q ^1d2f1f47e1612640; then echo 'STOP: the script did not copy cleanly. Upload step N2d again.'
else $PY -B ~/n2_grids_v2.py submit 2>&1 | cut -c1-240
  JID=$($PY -c "import json; print(json.load(open('$G/jobs.json'))['grid'])" 2>/dev/null)
  if [ -n "$JID" ]; then echo "waiting for job $JID (checks every minute; Ctrl+C stops the wait, the job keeps going)"
    while squeue -h -j $JID 2>/dev/null | grep -q .; do sleep 60; done; bash ~/step_N2e_grids_v2_status.sh; fi
fi
