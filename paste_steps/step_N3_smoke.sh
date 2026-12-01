P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n3_smoke.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting (AGRIF) D0 > D1 > D2, step N3: AGRIF build, child initial files, 2-hour smoke run.

    PY -B n3_smoke.py submit    login node: checks, writes the three job scripts, queues build + inputs, then
                                the smoke run after both succeed
    PY -B n3_smoke.py inputs    (job) child grids, child initial files, croco.in / .1 / .2
    PY -B n3_smoke.py check     (end of the run job) sanity of the three history files
    PY -B n3_smoke.py status    job states, build/inputs/run logs, timing and the check

Build: a copy of the R4 source (the executable nb32 runs), with `#define EXACT_RESTART` replaced by
       `#undef EXACT_RESTART` + `#define AGRIF` (1-way nesting), 12 x 8 MPI layout as R4. Nothing else changes;
       the compiled-macro difference against R4 is printed.
Start: 1 July 2024 00:00 from the nb32 June 2024 restart (grid B, 32 levels), as nb32's own July run.
       D1 and D2 initial files are interpolated from that D0 state (horizontal linear, land filled from the
       nearest ocean, vertical linear onto the child's own s-levels, constant below the parent's bottom).
Run:   2 model hours (D0 120 steps of 60 s, D1 dt 5 s, D2 dt 2.5 s), 96 ranks on one Turin node, hourly history
       on every grid. Everything is written under WORK/ONLINE_NEST_R1/n3_smoke.
"""
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import numpy as np

P = Path('/ibex/project/c2383/CROCO_SETUP')
W = P / 'WORK'
HOME = W / 'ONLINE_NEST_R1'
SET = HOME / 'grids_v2/SET'
N3 = HOME / 'n3_smoke'
INP = N3 / 'inputs'
PY = P / 'ENVS/croco_pyenv/bin/python'
R4 = P / 'BUILDS/CROCO_PARENT_D0/GATE3U_EXACT_RESTART_R4_MPI96_12X8/52219017'
R4_PATHS = ('/ibex/user/meleg/CROCO_SETUP/BUILDS/CROCO_PARENT_D0/GATE3U_EXACT_RESTART_R4_MPI96_12X8/52219017', str(R4))
NB32_JUL = W / 'D0_NB32_2023_R1/runs/2024-07'
D0GRID = W / 'REDSEA_BATHY_R1/d0_grid/B_merged/CROCO_FILES/croco_grd_d0_merged.nc'
SHA = {SET / 'croco_grd.nc': '584e94568b65d35c', SET / 'croco_grd.nc.1': '290f53e0b3a6ae48', SET / 'croco_grd.nc.2': '02d81e340e965d05'}
MODULES = 'intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22'
START = datetime(2024, 7, 1)
HOURS = 2
CHILD = {1: dict(dt=5.0, r=12, sponge='2000.   20.'), 2: dict(dt=2.5, r=24, sponge='400.   4.')}  # r = steps per D0 step
RING = 8  # D2 cells next to its boundary that take D1's land mask
KEYS = ('AGRIF', 'AGRIF_2WAY', 'EXACT_RESTART', 'MPI', 'SPLITTING_X', 'SPLITTING_ETA', 'TIDES', 'SSH_TIDES', 'UV_TIDES',
        'POT_TIDES', 'FRC_BRY', 'CLIMATOLOGY', 'TCLIMATOLOGY', 'ZCLIMATOLOGY', 'M2CLIMATOLOGY', 'SPONGE', 'BULK_FLUX',
        'ONLINE', 'ERA_ECMWF', 'GLS_MIXING', 'LMD_MIXING', 'NEW_S_COORD', 'OBC_NORTH', 'OBC_SOUTH', 'SALINITY',
        'NONLIN_EOS', 'UV_ADV', 'UV_HADV_UP3', 'TS_HADV_RSUP3', 'SPHERICAL', 'CURVGRID', 'MASKING', 'WET_DRY')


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


def sha(p):
    import hashlib
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def nb32_run():
    """The nb32 July 2024 run folder that finished (its croco.in is the template)."""
    ok = [d for d in sorted(NB32_JUL.iterdir()) if d.is_dir() and (d / 'croco.in').exists()
          and 'MAIN: DONE' in (d / 'croco.out').read_text(errors='replace')[-5000:]]
    req(ok, f'no finished nb32 run in {NB32_JUL}')
    return ok[-1]


def initial_of(text):
    m = re.search(r'\ninitial:[^\n]*\n\s*(\d+)\s*\n\s*(\S+)', text)
    req(m, 'no initial block in the nb32 croco.in')
    return int(m.group(1)), Path(m.group(2))


# ---------------------------------------------------------------- croco.in editing
def block(lines, header, new):
    """Replace the len(new) non-blank lines after the single line starting with `header`."""
    hits = [i for i, l in enumerate(lines) if l.split(':')[0].strip() == header.rstrip(':') and l.lstrip().startswith(header)]
    req(len(hits) == 1, f'expected one "{header}" line in croco.in, found {len(hits)}')
    i = hits[0] + 1
    old = []
    for v in new:
        while not lines[i].strip():
            i += 1
        old.append(lines[i].strip())
        lines[i] = '    ' + v
        i += 1
    return old


def make_ins(template):
    big = 10 ** 7
    out, log = {}, []
    for lev in (0, 1, 2):
        lines = template.split('\n')
        r = 1 if lev == 0 else CHILD[lev]['r']
        dt = 60 if lev == 0 else CHILD[lev]['dt']
        sfx = '' if lev == 0 else f'.{lev}'
        ch = [('title:', [f'ONLINE_NEST_R1 N3 smoke D{lev} (AGRIF level {lev}), start 2024-07-01, {HOURS} h']),
              ('time_stepping:', [f'{HOURS * 60 * r} {dt:g} 30 {60 * r}']),
              ('restart:', [f'{big} -2', f'croco_rst.nc{sfx}']),
              ('history:', [f'T {60 * r} 0', f'croco_his.nc{sfx}']),
              ('averages:', [f'0 {big} 0', f'croco_avg.nc{sfx}'])]
        if lev:
            ch += [('grid:', [f'CROCO_FILES/croco_grd.nc{sfx}']),
                   ('initial:', ['1', f'CROCO_FILES/croco_ini.nc{sfx}']),
                   ('sponge:', [CHILD[lev]['sponge']])]
        for h, new in ch:
            old = block(lines, h, new)
            log.append(f'D{lev} {h:16s} {" | ".join(old)}  ->  {" | ".join(new)}')
        out[f'croco.in{sfx}'] = '\n'.join(lines)
    return out, log


# ---------------------------------------------------------------- initial files
def grid(f):
    from netCDF4 import Dataset
    with Dataset(f) as d:
        g = {k: np.asarray(d[k][:], 'f8') for k in ('lon_rho', 'lat_rho', 'lon_u', 'lat_u', 'lon_v', 'lat_v', 'h', 'mask_rho', 'angle')}
    req(np.abs(g['angle']).max() < 1e-6, f'{f}: rotated grid (angle != 0), the interpolation assumes lon/lat axes')
    return g


def scoord(src):
    """theta_s, theta_b, hc, sc_r, Cs_r, sc_w, Cs_w and Vtransform from the parent restart (variables or attributes)."""
    def get(k):
        if k in src.variables:
            return np.asarray(src[k][:], 'f8')
        if k in src.ncattrs():
            return np.asarray(src.getncattr(k), 'f8')
        return None
    s = {k: get(k) for k in ('hc', 'sc_r', 'Cs_r', 'sc_w', 'Cs_w', 'Vtransform', 'theta_s', 'theta_b')}
    print('restart s-coordinate info present:', [k for k in s if s[k] is not None], flush=True)
    # missing pieces: CROCO NEW_S_COORD (Vtransform 2) with the croco.in values theta_s 7, theta_b 2, hc 200
    ths = 7.0 if s['theta_s'] is None else float(np.ravel(s['theta_s'])[0])
    thb = 2.0 if s['theta_b'] is None else float(np.ravel(s['theta_b'])[0])
    s['hc'] = 200.0 if s['hc'] is None else float(np.ravel(s['hc'])[0])
    s['Vtransform'] = 2 if s['Vtransform'] is None else int(np.ravel(s['Vtransform'])[0])
    N = int(src.dimensions['s_rho'].size)
    calc = {'sc_r': (np.arange(1, N + 1) - N - 0.5) / N, 'sc_w': (np.arange(0, N + 1) - N) / N}
    for k in ('r', 'w'):
        sc = calc['sc_' + k]
        csrf = (1 - np.cosh(ths * sc)) / (np.cosh(ths) - 1) if ths > 0 else -sc ** 2
        calc['Cs_' + k] = (np.exp(thb * csrf) - 1) / (1 - np.exp(-thb)) if thb > 0 else csrf
    for k, v in calc.items():
        if s[k] is not None and np.size(s[k]) == v.size:
            print(f'  {k}: restart vs computed max difference {np.abs(np.ravel(s[k]) - v).max():.2e}', flush=True)
        else:
            s[k] = v
    req(s['Vtransform'] == 2, f'Vtransform {s["Vtransform"]}: the computed levels assume 2 (NEW_S_COORD)')
    s.update(theta_s=ths, theta_b=thb)
    return s


def zlev(h, zeta, sc, cs, s):
    """z of s-levels (len(sc), ...) for depth h and free surface zeta."""
    sc, cs = sc[:, None, None], cs[:, None, None]
    if s['Vtransform'] == 2:
        return zeta + (zeta + h) * (s['hc'] * sc + h * cs) / (s['hc'] + h)
    z0 = s['hc'] * sc + (h - s['hc']) * cs
    return z0 + zeta * (1 + z0 / h)


def filled(a, wet):
    from scipy.ndimage import distance_transform_edt
    idx = distance_transform_edt(~wet, return_distances=False, return_indices=True)
    return a[..., idx[0], idx[1]]


def hinterp(field, lon_ax, lat_ax, lon, lat):
    """Linear interpolation on a lon/lat-axis grid; field (..., ny, nx) -> (..., child shape)."""
    from scipy.ndimage import map_coordinates
    fi = np.interp(lon, lon_ax, np.arange(lon_ax.size))
    fj = np.interp(lat, lat_ax, np.arange(lat_ax.size))
    req(lon.min() >= lon_ax[0] and lon.max() <= lon_ax[-1] and lat.min() >= lat_ax[0] and lat.max() <= lat_ax[-1], 'child outside parent')
    f2 = field.reshape((-1,) + field.shape[-2:])
    return np.stack([map_coordinates(x, [fj, fi], order=1, mode='nearest') for x in f2]).reshape(field.shape[:-2] + lon.shape)


def vinterp(zc, zp, fp):
    """Column-wise linear interpolation in z; constant beyond the parent's top and bottom levels."""
    n = zp.shape[0]
    out = np.empty(zc.shape)
    for k in range(zc.shape[0]):
        cnt = (zp < zc[k][None]).sum(0)
        hi = np.clip(cnt, 1, n - 1); lo = hi - 1
        zl, zh = np.take_along_axis(zp, lo[None], 0)[0], np.take_along_axis(zp, hi[None], 0)[0]
        fl, fh = np.take_along_axis(fp, lo[None], 0)[0], np.take_along_axis(fp, hi[None], 0)[0]
        w = np.clip((zc[k] - zl) / np.where(zh > zl, zh - zl, 1), 0, 1)
        out[k] = fl + w * (fh - fl)
    return out


def make_ini(rst, rec, parent, child, out):
    from netCDF4 import Dataset
    with Dataset(rst) as d:
        s = scoord(d)
        tv = next(k for k in ('scrum_time', 'ocean_time', 'time') if k in d.variables)
        t = float(d[tv][rec]); tunits = getattr(d[tv], 'units', 'second')
        f = {k: np.ma.filled(d[k][rec], 0.).astype('f8') for k in ('zeta', 'u', 'v', 'temp', 'salt')}
    N = s['sc_r'].size
    wr = parent['mask_rho'] > 0
    wu, wv = wr[:, 1:] & wr[:, :-1], wr[1:] & wr[:-1]
    ax = {'r': (parent['lon_rho'][0], parent['lat_rho'][:, 0]), 'u': (parent['lon_u'][0], parent['lat_u'][:, 0]),
          'v': (parent['lon_v'][0], parent['lat_v'][:, 0])}
    hp = {'r': parent['h'], 'u': .5 * (parent['h'][:, 1:] + parent['h'][:, :-1]), 'v': .5 * (parent['h'][1:] + parent['h'][:-1])}
    zeta = filled(f['zeta'], wr)
    zp = {'r': zeta, 'u': .5 * (zeta[:, 1:] + zeta[:, :-1]), 'v': .5 * (zeta[1:] + zeta[:-1])}
    pts = {'r': (child['lon_rho'], child['lat_rho']), 'u': (child['lon_u'], child['lat_u']), 'v': (child['lon_v'], child['lat_v'])}
    zc = hinterp(zeta, *ax['r'], *pts['r'])
    hc = {'r': child['h'], 'u': .5 * (child['h'][:, 1:] + child['h'][:, :-1]), 'v': .5 * (child['h'][1:] + child['h'][:-1])}
    zcc = {'r': zc, 'u': .5 * (zc[:, 1:] + zc[:, :-1]), 'v': .5 * (zc[1:] + zc[:-1])}
    res = {'zeta': zc}
    for name, kind, wet in (('temp', 'r', wr), ('salt', 'r', wr), ('u', 'u', wu), ('v', 'v', wv)):
        zpar = hinterp(zlev(hp[kind], zp[kind], s['sc_r'], s['Cs_r'], s), *ax[kind], *pts[kind])
        fpar = hinterp(filled(f[name], wet), *ax[kind], *pts[kind])
        res[name] = vinterp(zlev(hc[kind], zcc[kind], s['sc_r'], s['Cs_r'], s), zpar, fpar)
    for b, kind in (('ubar', 'u'), ('vbar', 'v')):
        dz = np.diff(zlev(hc[kind], zcc[kind], s['sc_w'], s['Cs_w'], s), axis=0)
        res[b] = (res[kind] * dz).sum(0) / dz.sum(0)
    ny, nx = child['h'].shape
    with Dataset(out, 'w', format='NETCDF3_64BIT_OFFSET') as o:
        for k, n in (('xi_rho', nx), ('xi_u', nx - 1), ('eta_rho', ny), ('eta_v', ny - 1), ('s_rho', N), ('s_w', N + 1), ('time', None)):
            o.createDimension(k, n)
        o.title = f'ONLINE_NEST_R1 child initial state interpolated from {rst} record {rec + 1}'
        o.type = 'INITIAL file'
        for k in ('theta_s', 'theta_b'):
            if s[k] is not None:
                o.setncattr(k, float(np.ravel(s[k])[0]))
        o.hc = s['hc']
        for k, dims in (('sc_r', ('s_rho',)), ('Cs_r', ('s_rho',)), ('sc_w', ('s_w',)), ('Cs_w', ('s_w',))):
            o.createVariable(k, 'f8', dims)[:] = s[k]
            o.setncattr(k, s[k])
        o.createVariable('Vtransform', 'i4')[:] = s['Vtransform']
        for k in ('scrum_time', 'ocean_time', 'time'):
            v = o.createVariable(k, 'f8', ('time',)); v.units = tunits; v.long_name = 'time since initialization'; v[0] = t
        dims = {'zeta': ('eta_rho', 'xi_rho'), 'ubar': ('eta_rho', 'xi_u'), 'vbar': ('eta_v', 'xi_rho'),
                'u': ('s_rho', 'eta_rho', 'xi_u'), 'v': ('s_rho', 'eta_v', 'xi_rho'),
                'temp': ('s_rho', 'eta_rho', 'xi_rho'), 'salt': ('s_rho', 'eta_rho', 'xi_rho')}
        for k, dd in dims.items():
            v = o.createVariable(k, 'f8', ('time',) + dd)
            v[0] = res[k]
    m = child['mask_rho'] > 0
    rep = {'file': str(out), 'time': t, 'time_units': tunits, 'Vtransform': s['Vtransform'], 'hc': s['hc'], 'N': N}
    for k in ('zeta', 'temp', 'salt', 'ubar', 'vbar'):
        a = res[k] if k in ('ubar', 'vbar') else (res[k][-1] if res[k].ndim == 3 else res[k])
        mm = m if a.shape == m.shape else (m[:, 1:] & m[:, :-1] if a.shape[1] == m.shape[1] - 1 else m[1:] & m[:-1])
        rep[k + ('_surface' if k in ('temp', 'salt') else '')] = [round(float(a[mm].min()), 3), round(float(a[mm].max()), 3), int(np.isnan(a).sum())]
    rep['temp_bottom'] = [round(float(res['temp'][0][m].min()), 3), round(float(res['temp'][0][m].max()), 3)]
    print('ini', json.dumps(rep), flush=True)
    return rep


def inputs():
    from netCDF4 import Dataset
    for p, s in SHA.items():
        req(sha(p).startswith(s), f'{p} changed since N2d')
    run = nb32_run()
    tpl = (run / 'croco.in').read_text()
    nrrec, rst = initial_of(tpl)
    c = INP / 'CROCO_FILES'
    req(not INP.exists(), f'{INP} exists (move it aside to rebuild)')
    c.mkdir(parents=True)
    shutil.copyfile(SET / 'croco_grd.nc.1', c / 'croco_grd.nc.1')
    shutil.copyfile(SET / 'croco_grd.nc.2', c / 'croco_grd.nc.2')
    shutil.copyfile(SET / 'AGRIF_FixedGrids.in', INP / 'AGRIF_FixedGrids.in')
    d0, d1 = grid(SET / 'croco_grd.nc'), grid(c / 'croco_grd.nc.1')
    # D2 boundary ring: take D1's land mask so the boundary values come from D1 water (60 cells differed)
    with Dataset(c / 'croco_grd.nc.2', 'a') as d:
        lon, lat = np.asarray(d['lon_rho'][:]), np.asarray(d['lat_rho'][:])
        m = np.asarray(d['mask_rho'][:], 'f8')
        fi = np.rint(np.interp(lon, d1['lon_rho'][0], np.arange(d1['lon_rho'].shape[1]))).astype(int)
        fj = np.rint(np.interp(lat, d1['lat_rho'][:, 0], np.arange(d1['lat_rho'].shape[0]))).astype(int)
        mp = d1['mask_rho'][fj, fi]
        ring = np.zeros(m.shape, bool); ring[:RING] = ring[-RING:] = ring[:, :RING] = ring[:, -RING:] = True
        diff = int((ring & (m != mp)).sum())
        m[ring] = mp[ring]
        d['mask_rho'][:] = m
        d.setncattr('online_nest_ring', f'mask_rho in the outer {RING} cells taken from D1 (nearest); {diff} cells changed')
        print(f'D2 ring: {diff} mask cells in the outer {RING} set to the D1 mask; D2 land now {int((m == 0).sum())} cells', flush=True)
    d2 = grid(c / 'croco_grd.nc.2')
    print(f'parent restart {rst} record {nrrec}', flush=True)
    rep = {'nb32_run': str(run), 'restart': str(rst), 'nrrec': nrrec}
    rep['D1'] = make_ini(rst, nrrec - 1, d0, d1, c / 'croco_ini.nc.1')
    rep['D2'] = make_ini(rst, nrrec - 1, d0, d2, c / 'croco_ini.nc.2')
    expect = (START - datetime(2000, 1, 1)).total_seconds()
    rep['start_time_check'] = f'restart time {rep["D1"]["time"]:.0f} s vs 2024-07-01 since 2000-01-01 {expect:.0f} s'
    print(rep['start_time_check'], flush=True)
    ins, log = make_ins(tpl)
    for k, t in ins.items():
        (INP / k).write_text(t)
    print('\n'.join(log), flush=True)
    rep['croco_in_changes'] = log
    (INP / 'inputs_report.json').write_text(json.dumps(rep, indent=1))
    print('INPUTS_OK', flush=True)


# ---------------------------------------------------------------- after the run
def check(run_dir):
    from netCDF4 import Dataset
    run_dir = Path(run_dir)
    res = {}
    for lev, sfx in ((0, ''), (1, '.1'), (2, '.2')):
        f = run_dir / f'croco_his.nc{sfx}'
        if not f.exists():
            res[f'D{lev}'] = 'no history file'; continue
        g = grid(run_dir / 'CROCO_FILES' / f'croco_grd.nc{sfx}')
        m = g['mask_rho'] > 0
        with Dataset(f) as d:
            nt = d.dimensions['time'].size
            r = {'records': nt}
            z, t = np.ma.filled(d['zeta'][-1], np.nan).astype('f8'), np.ma.filled(d['temp'][-1, -1], np.nan).astype('f8')
            u, v = np.ma.filled(d['u'][-1], 0.).astype('f8'), np.ma.filled(d['v'][-1], 0.).astype('f8')
            r['zeta_min_max'] = [round(float(np.nanmin(z[m])), 3), round(float(np.nanmax(z[m])), 3)]
            r['sst_min_max'] = [round(float(np.nanmin(t[m])), 2), round(float(np.nanmax(t[m])), 2)]
            r['max_abs_u_v'] = [round(float(np.nanmax(np.abs(u))), 3), round(float(np.nanmax(np.abs(v))), 3)]
            r['nan'] = int(np.isnan(z[m]).sum() + np.isnan(t[m]).sum() + np.isnan(u).sum() + np.isnan(v).sum())
            if nt > 1:
                z0 = np.ma.filled(d['zeta'][0], np.nan).astype('f8')
                r['zeta_change_rms'] = round(float(np.sqrt(np.mean((z - z0)[m] ** 2))), 4)
        res[f'D{lev}'] = r
    ok = all(isinstance(r, dict) and r['nan'] == 0 and max(r['max_abs_u_v']) < 3 for r in res.values())
    print('check', json.dumps(res), flush=True)
    print('CHECK_OK' if ok else 'CHECK_PROBLEM', flush=True)
    (run_dir / 'check.json').write_text(json.dumps(res, indent=1))


# ---------------------------------------------------------------- job scripts
BUILD = r'''#!/bin/bash
#SBATCH --job-name=ONEST_build
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --export=NONE
#SBATCH --output=@N3@/logs/build_%j.out
#SBATCH --error=@N3@/logs/build_%j.err
# AGRIF build: R4 source with EXACT_RESTART replaced by AGRIF (1-way), 12 x 8 as R4. Nothing else changes.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1
R4=@R4@
B=@N3@/build/$SLURM_JOB_ID
test ! -e $B
mkdir -p $B/EVIDENCE
cp -a $R4/SOURCE $B/SOURCE
chmod -R u+w $B/SOURCE
C=$B/SOURCE/OCEAN/cppdefs.h
test "$(grep -c '^#define EXACT_RESTART *$' $C)" = 1
L=$(grep -n '^#define EXACT_RESTART *$' $C | cut -d: -f1)
I=$(grep -n -E '^# *include +"cppdefs_dev.h"' $C | head -1 | cut -d: -f1)
echo "EXACT_RESTART line $L, cppdefs_dev.h include line $I" | tee $B/EVIDENCE/cppdefs_edit.txt
[ -n "$I" ] && [ -n "$L" ] || { echo "STOP: EXACT_RESTART or the cppdefs_dev.h include not found"; exit 1; }
sed -n "$((I-6)),$((L+3))p" $C | sed 's/^/  before| /' | tee -a $B/EVIDENCE/cppdefs_edit.txt
# EXACT_RESTART off where R4 defines it; AGRIF on just before cppdefs_dev.h (after the configuration blocks,
# which #undef AGRIF, and before the AGRIF defaults in cppdefs_dev.h)
sed -i "${L}s/.*/#undef EXACT_RESTART  \/* ONLINE_NEST_R1: AGRIF cannot use EXACT_RESTART *\//" $C
sed -i "${I}i #undef AGRIF_2WAY" $C
sed -i "${I}i #define AGRIF  /* ONLINE_NEST_R1: online nesting D0 > D1 > D2, 1-way */" $C
sed -n "$((I-6)),$((L+5))p" $C | sed 's/^/  after | /' | tee -a $B/EVIDENCE/cppdefs_edit.txt
test "$(grep -c '^#define EXACT_RESTART' $C)" = 0
n=0
for old in @OLDPATHS@; do
  c=$(grep -c "$old" $B/SOURCE/OCEAN/jobcomp || true); n=$((n+c))
  sed -i "s|$old|$B|g" $B/SOURCE/OCEAN/jobcomp
done
echo "jobcomp_paths_redirected=$n"
test $n -ge 4
grep -n -E '^(SOURCE|SCRDIR|RUNDIR|ROOT_DIR)=' $B/SOURCE/OCEAN/jobcomp
! grep -q 'GATE3U_EXACT_RESTART_R4' $B/SOURCE/OCEAN/jobcomp
module purge
module load @MODULES@
cd $B/SOURCE/OCEAN
set +e
./jobcomp --jobs $SLURM_CPUS_PER_TASK > $B/EVIDENCE/jobcomp.stdout 2> $B/EVIDENCE/jobcomp.stderr
st=$?
set -e
echo "compile_exit_status=$st"
if [ $st -ne 0 ] || [ ! -x $B/croco ]; then
  echo "BUILD_FAILED"; grep -n -i -E "error|undefined|cannot" $B/EVIDENCE/jobcomp.stdout $B/EVIDENCE/jobcomp.stderr | head -40
  tail -30 $B/EVIDENCE/jobcomp.stdout; tail -30 $B/EVIDENCE/jobcomp.stderr; exit 1
fi
cpp -dM -I $B/COMPILE $B/COMPILE/cppdefs.h | sort > $B/EVIDENCE/compiled_cpp_macros.txt
grep -Eq '^#define AGRIF( |$)' $B/EVIDENCE/compiled_cpp_macros.txt
! grep -Eq '^#define EXACT_RESTART( |$)' $B/EVIDENCE/compiled_cpp_macros.txt
diff $R4/EVIDENCE/compiled_cpp_macros.txt $B/EVIDENCE/compiled_cpp_macros.txt > $B/EVIDENCE/macro_diff_vs_R4.txt || true
echo "compiled-macro difference against R4 ($(grep -c '^[<>]' $B/EVIDENCE/macro_diff_vs_R4.txt) lines):"
grep '^[<>]' $B/EVIDENCE/macro_diff_vs_R4.txt | head -60
ldd $B/croco > $B/EVIDENCE/executable_ldd.txt
! grep -q 'not found' $B/EVIDENCE/executable_ldd.txt
chmod 0555 $B/croco
echo $B/croco > @N3@/BUILD_EXE
echo "BUILD_OK exe=$B/croco sha=$(sha256sum $B/croco | cut -c1-16)"
'''

INPUTS = r'''#!/bin/bash
#SBATCH --job-name=ONEST_inputs
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=@N3@/logs/inputs_%j.out
#SBATCH --error=@N3@/logs/inputs_%j.err
set -euo pipefail
umask 007
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
module purge
module load @MODULES@
"@PY@" -B @ME@ inputs
'''

RUN = r'''#!/bin/bash
#SBATCH --job-name=ONEST_smoke
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --constraint=cpu_amd_epyc_9655
#SBATCH --nodes=1
#SBATCH --ntasks=96
#SBATCH --cpus-per-task=1
#SBATCH --mem=160G
#SBATCH --time=01:30:00
#SBATCH --export=NONE
#SBATCH --output=@N3@/logs/run_%j.out
#SBATCH --error=@N3@/logs/run_%j.err
# D0 > D1 > D2 smoke run: 2 model hours from 1 July 2024, 96 ranks (12 x 8) on one Turin node.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 FORT_BUFFERED=false SLURM_EXPORT_ENV=ALL
NB=@NB@
INP=@N3@/inputs
EXE=$(cat @N3@/BUILD_EXE)
RUN=@N3@/run_12x8/$SLURM_JOB_ID
test ! -e $RUN
mkdir -p $RUN/CROCO_FILES $RUN/EVIDENCE
cp $INP/croco.in $INP/croco.in.1 $INP/croco.in.2 $INP/AGRIF_FixedGrids.in $RUN/
for f in $NB/CROCO_FILES/*; do ln -s "$(readlink -f $f)" $RUN/CROCO_FILES/$(basename $f); done
for f in $INP/CROCO_FILES/*; do ln -s $f $RUN/CROCO_FILES/$(basename $f); done
test -e $NB/ERA5 && ln -s "$(readlink -f $NB/ERA5)" $RUN/ERA5
ls -la $RUN/CROCO_FILES > $RUN/EVIDENCE/croco_files.txt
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
echo "job=$SLURM_JOB_ID status=$ST ranks=$SLURM_NTASKS node=$SLURM_JOB_NODELIST $(awk -v a=$T0 -v b=$T1 -v f=${FIRST:-0} -v h=@HOURS@ 'BEGIN{printf "wall_s=%.0f init_s=%.0f s_per_model_day_incl_init=%.0f", b-a, (f>0?f-a:-1), (b-a)*24/h}')" | tee EVIDENCE/result.txt
"@PY@" -B @ME@ check $RUN || true
exit $ST
'''


def render(t, run):
    return (t.replace('@N3@', str(N3)).replace('@R4@', str(R4)).replace('@OLDPATHS@', ' '.join(R4_PATHS))
            .replace('@MODULES@', MODULES).replace('@PY@', str(PY)).replace('@ME@', str(HOME / 'n3_smoke.py'))
            .replace('@NB@', str(run)).replace('@HOURS@', str(HOURS)))


def submit():
    js = N3 / 'jobs.json'
    if js.exists():  # an earlier try whose build or inputs failed (so the run never started) may be retried
        j = json.loads(js.read_text())
        st = {k: (subprocess.run(['sacct', '-j', v, '-X', '-n', '-o', 'State'], capture_output=True, text=True).stdout.split() or ['?'])[0]
              for k, v in j.items()}
        bad = ('FAILED', 'CANCELLED', 'TIMEOUT', 'OUT_OF_MEMORY')
        req((st['build'] in bad or st['inputs'] in bad) and st['run'] in ('PENDING', 'CANCELLED', 'CANCELLED+'),
            f'{js} exists for jobs {j} ({st}): already submitted (use the status step)')
        if st['run'] == 'PENDING':
            subprocess.run(['scancel', j['run']])
        js.rename(N3 / f'jobs_{j["build"]}_failed.json')
        if INP.exists():
            INP.rename(N3 / f'inputs.failed_{j["inputs"]}')
        print(f'earlier try {j} ({st}) set aside; its waiting run job cancelled; resubmitting', flush=True)
    for p, s in SHA.items():
        req(p.exists() and sha(p).startswith(s), f'{p} missing or changed since N2d')
    run = nb32_run()
    tpl = (run / 'croco.in').read_text()
    nrrec, rst = initial_of(tpl)
    print(f'nb32 July run {run}\n  initial: record {nrrec} of {rst} (exists {rst.exists()})')
    req(rst.exists(), 'restart missing')
    for f in sorted((run / 'CROCO_FILES').iterdir()):
        print(f'  CROCO_FILES/{f.name} -> {f.resolve()}')
    g = (run / 'CROCO_FILES/croco_grd.nc').resolve()
    req(sha(g).startswith(SHA[SET / 'croco_grd.nc']), f'nb32 grid {g} is not grid B')
    print('  nb32 grid is grid B: OK')
    m = re.search(r'\nonline:[^\n]*\n[^\n]*\n\s*(\S+)', tpl)
    print('  online ERA5 block:', m.group(0).strip().replace('\n', ' | ') if m else 'none found')
    print('  ERA5 link in the run folder:', (run / 'ERA5').resolve() if (run / 'ERA5').exists() else 'none')
    ins, log = make_ins(tpl)   # proves every croco.in edit applies
    print('croco.in changes:\n  ' + '\n  '.join(log))
    mac = R4 / 'EVIDENCE/compiled_cpp_macros.txt'
    if mac.exists():
        defs = {ln.split()[1]: ' '.join(ln.split()[2:]) for ln in mac.read_text().splitlines() if ln.startswith('#define ')}
        print('R4 keys:', ', '.join(f'{k}{"=" + defs[k] if defs.get(k) else ""}' if k in defs else f'-{k}' for k in KEYS))
    O = R4 / 'SOURCE/OCEAN'
    sh(f'grep -n -B2 -A2 -E "call get_bry|call get_tides|call clm_tides|call get_clm|call get_ssh" {O}/step.F {O}/main.F {O}/zoom.F | grep -i -E "agrif|call|if" | head -30')
    sh(f'grep -n -i -E "agrif" {O}/get_initial.F | head -8; grep -n -E "time_step|scrum_time|nf_inq_varid.*(tke|AKv|gls)" {O}/get_initial.F | head -12')
    for d in ('logs', 'build'):
        (N3 / d).mkdir(parents=True, exist_ok=True)
    shutil.copyfile(Path(__file__).resolve(), HOME / 'n3_smoke.py')
    for name, t in (('build.slurm', BUILD), ('inputs.slurm', INPUTS), ('run.slurm', RUN)):
        (N3 / name).write_text(render(t, run))
        r = subprocess.run(['bash', '-n', str(N3 / name)], capture_output=True, text=True)
        req(r.returncode == 0, f'{name}: {r.stderr}')

    def sb(*a):
        r = subprocess.run(['sbatch', '--parsable', *a], capture_output=True, text=True)
        req(r.returncode == 0, f'sbatch {a}: {r.stderr}')
        return r.stdout.strip().split(';')[0]
    jb = sb(str(N3 / 'build.slurm'))
    ji = sb(str(N3 / 'inputs.slurm'))
    jr = sb(f'--dependency=afterok:{jb}:{ji}', str(N3 / 'run.slurm'))
    js.write_text(json.dumps({'build': jb, 'inputs': ji, 'run': jr}))
    print(f'SUBMITTED build {jb}, inputs {ji}, smoke run {jr} (starts after both succeed)')


def status():
    js = N3 / 'jobs.json'
    req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    print('jobs', j)
    sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%14,State,Elapsed,ExitCode,NodeList%16')
    sh(f'grep -E "EXACT_RESTART line|^#|jobcomp_paths|compile_exit|BUILD_|compiled-macro|^[<>]|error|STOP" {N3}/logs/build_{j["build"]}.out | head -70; '
       f'tail -n 8 {N3}/logs/build_{j["build"]}.err', 90)
    sh(f'cut -c1-700 {N3}/logs/inputs_{j["inputs"]}.out | grep -v -E "^(Loading|  Loading|Intel|Open MPI|UCX|$)" | tail -40; tail -n 8 {N3}/logs/inputs_{j["inputs"]}.err', 60)
    rd = N3 / 'run_12x8' / j['run']
    if rd.exists():
        sh(f'cat {rd}/EVIDENCE/result.txt 2>/dev/null; grep -E "check|CHECK" {N3}/logs/run_{j["run"]}.out | cut -c1-900')
        sh(f'grep -n -i -E "error|warn|not found|cannot|blow|nan|abort|MAIN" {rd}/croco.out | head -40', 40)
        sh(f'head -c 3000 {rd}/croco.err; echo; grep -n -E "^ *[0-9]+ +[0-9]+\\.[0-9]+" {rd}/croco.out | head -6; '
           f'grep -n -E "^ *[0-9]+ +[0-9]+\\.[0-9]+" {rd}/croco.out | tail -6', 40)
        sh(f'tail -n 25 {rd}/croco.out', 25)
    else:
        print('run folder not created yet (the run waits for build and inputs)')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'inputs': inputs, 'status': status}[cmd]()
PYEOF
if ! sha256sum ~/n3_smoke.py | grep -q ^8bb8bf3d1cfd4aba; then echo 'STOP: the script did not copy cleanly. Upload step N3 again.'
else $PY -B ~/n3_smoke.py submit 2>&1 | cut -c1-300; fi
