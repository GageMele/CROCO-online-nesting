#!/bin/bash
# Step N12c: where the D1 fast cells of the N12 run (D1 Fix A) are, all 31 days, next to the same table for N11 dt25.
# Read-only analysis in one batch job (nothing analytical on the login node).
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python; W=$P/WORK/ONLINE_NEST_R1; L=$W/n12_d1nudge/logs
cat > ~/n11c_d1fast.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting step N11c: where and why D1 has currents > 1.5 m/s on days 27-30 of the July 2024 month runs.

    PY -B n11c_d1fast.py                       (batch job; N11 dt25 run, days 25-31; writes nothing)
    PY -B n11c_d1fast.py RUN_DIR FIRST LAST    (batch job; any month run folder and day window, e.g. the N12 run)

Both N11 runs show the same D1 fast cells (D1 does not depend on the D2 step), up to 2.09 m/s and 2457 cells. Before
deciding anything we need to know whether this is an edge / sponge artefact like the N5 D1 north-edge jet, a
numerical problem in the interior, or a real event that the parent also shows. For days 25-31 this prints, per
3-hourly D1 record with fast cells: how many, how many within 20 cells of an open edge (the blended zone), the
nearest edge, the s-levels and depths, the position of the fastest cell; then the parent D0 speed at the same place
and time from the standalone D0 run that drives the nest; and the daily wind stress over D1 for the whole month.
"""
import sys
from pathlib import Path

import numpy as np

HOME = Path('/ibex/project/c2383/CROCO_SETUP/WORK/ONLINE_NEST_R1')
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n5_fix as n5  # noqa: E402
import n11_month as m  # noqa: E402

FAST = 1.5
FIRST_DAY, LAST_DAY = 25, 31


def tvar(d):
    """Model time in days from a CROCO history file (seconds in 'time' or 'scrum_time')."""
    for k in ('time', 'scrum_time', 'ocean_time'):
        if k in d.variables:
            return np.asarray(d[k][:], 'f8') / 86400.
    raise KeyError('no time variable')


def speed3d(d, r):
    """Speed at rho points (interior), all levels: shape (N, M-2, L-2)."""
    u = np.ma.filled(d['u'][r], 0.); v = np.ma.filled(d['v'][r], 0.)
    return np.hypot(.5 * (u[:, 1:-1, 1:] + u[:, 1:-1, :-1]), .5 * (v[:, 1:, 1:-1] + v[:, :-1, 1:-1]))


def main():
    from netCDF4 import Dataset
    import json
    global FIRST_DAY, LAST_DAY
    if len(sys.argv) == 4:                      # any run folder and day window
        rd, FIRST_DAY, LAST_DAY = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    else:                                       # default: the N11 dt25 run, as in step N11c
        j = json.loads((m.N11 / 'jobs.json').read_text())
        rd = m.N11 / 'runs/dt25' / j['dt25']
    print(f'run {rd}, model days {FIRST_DAY}-{LAST_DAY}', flush=True)
    g = n3.grid(rd / 'CROCO_FILES/croco_grd.nc.1')
    M, L = g['h'].shape
    wet = (g['mask_rho'] > 0)[1:-1, 1:-1]
    lon, lat, h = (g[k][1:-1, 1:-1] for k in ('lon_rho', 'lat_rho', 'h'))
    jj, ii = np.mgrid[1:M - 1, 1:L - 1]
    edge = n5.edge_dist((M, L))[1:-1, 1:-1]
    side = np.select([jj == np.minimum.reduce([jj, M - 1 - jj, ii, L - 1 - ii]),
                      M - 1 - jj == np.minimum.reduce([jj, M - 1 - jj, ii, L - 1 - ii]),
                      ii == np.minimum.reduce([jj, M - 1 - jj, ii, L - 1 - ii])], ['south', 'north', 'west'], 'east')
    print(f'D1 grid {M}x{L}, lon {lon.min():.3f}-{lon.max():.3f}, lat {lat.min():.3f}-{lat.max():.3f}; '
          f'edge zone = within {n5.BLEND} cells of an open edge', flush=True)

    # parent: the standalone D0 run whose files drive the nest (same folder N8 and N11 use)
    nb = m.n8_nb()
    d0f = sorted(f for f in nb.glob('croco_his*.nc') if not f.name.endswith(('.1', '.2')))
    print(f'standalone D0 history files in {nb}: {[f.name for f in d0f]}', flush=True)
    d0 = None
    if d0f:
        g0 = n3.grid(nb / 'CROCO_FILES/croco_grd.nc') if (nb / 'CROCO_FILES/croco_grd.nc').exists() else None
        d0 = (Dataset(d0f[0]), g0)

    with Dataset(rd / 'croco_his.nc.1') as d:
        t = tvar(d)
        t0 = t[0]
        hc = None
        recs = [r for r in range(len(t)) if FIRST_DAY - 1 < t[r] - t0 <= LAST_DAY]
        print(f'\n--- D1 records with currents > {FAST} m/s, model days {FIRST_DAY}-{LAST_DAY} (day 1 = 1 July)')
        print('day.hh | cells, in edge zone, nearest edge (cells) and side | s-levels (0 = bottom) min-max, '
              'depth m min-max | fastest: m/s, lon, lat, edge dist, s-level, depth, surface speed there | D0 there')
        allfast = []
        daymax = {}                             # model day -> (speed, edge distance, side, s-level, depth, lon, lat)
        for r in recs:
            s = speed3d(d, r)
            s = np.where(wet[None], s, 0.)
            km, ym, xm = np.unravel_index(np.argmax(s), s.shape)
            dd = int(np.ceil(t[r] - t0 - 1e-9))
            if s.max() > daymax.get(dd, (0,))[0]:
                daymax[dd] = (float(s.max()), int(edge[ym, xm]), str(side[ym, xm]), int(km), float(h[ym, xm]),
                              float(lon[ym, xm]), float(lat[ym, xm]))
            f = s > FAST
            if not f.any():
                continue
            k, y, x = np.nonzero(f)
            kk, yy, xx = np.unravel_index(np.argmax(s), s.shape)
            ne = edge[y, x]
            sides = {sd: int((side[y, x][ne <= n5.BLEND] == sd).sum()) for sd in ('south', 'north', 'west', 'east')}
            day = t[r] - t0
            par = ''
            if d0 and d0[1] is not None:
                ds, g0 = d0
                td = tvar(ds)                        # absolute model days (days since 2000-01-01, as in the nest)
                rr = int(np.argmin(np.abs(td - t[r])))
                if abs(td[rr] - t[r]) <= 0.13:
                    s0 = speed3d(ds, rr)
                    l0, a0 = g0['lon_rho'][1:-1, 1:-1], g0['lat_rho'][1:-1, 1:-1]
                    near = np.unravel_index(np.argmin((l0 - lon[yy, xx]) ** 2 + (a0 - lat[yy, xx]) ** 2), l0.shape)
                    inbox = (l0 >= lon.min()) & (l0 <= lon.max()) & (a0 >= lat.min()) & (a0 <= lat.max())
                    par = f'{s0[:, near[0], near[1]].max():.2f} at the point, D0 max over D1 box {s0.max(0)[inbox].max():.2f}'
                else:
                    par = 'no D0 record within 3 h'
            allfast.append((day, int(f.sum()), int((ne <= n5.BLEND).sum())))
            print(f'{int(day) + 1:2d}.{int(round((day % 1) * 24)):02d} | {f.sum():5d} {int((ne <= n5.BLEND).sum()):5d} {ne.min():3d} '
                  f'{max(sides, key=sides.get) if (ne <= n5.BLEND).any() else "-":5s} | {k.min():2d}-{k.max():2d} '
                  f'{h[y, x].min():6.0f}-{h[y, x].max():6.0f} | {s.max():.2f} {lon[yy, xx]:.3f} {lat[yy, xx]:.3f} '
                  f'{edge[yy, xx]:3d} {kk:2d} {h[yy, xx]:6.0f} {s[-1, yy, xx]:.2f} | {par}', flush=True)
            if hc is None or s.max() > hc[0]:
                hc = (s.max(), r, kk, yy, xx)
        print('\n--- fastest D1 current of each model day: m/s, edge distance (cells), nearest side, s-level (31 = top), '
              'depth m, lon, lat')
        for dd in sorted(daymax):
            x = daymax[dd]
            print(f'day {dd:2d}: {x[0]:.2f} {x[1]:4d} {x[2]:5s} {x[3]:2d} {x[4]:6.0f} {x[5]:.3f} {x[6]:.3f}', flush=True)
        if allfast:
            tot, ez = sum(a[1] for a in allfast), sum(a[2] for a in allfast)
            print(f'TOTAL fast-cell records {len(allfast)}, cell-records {tot}, in the edge zone {ez} ({100 * ez / tot:.0f}%)')
            # the column at the strongest point, to see whether it is a surface jet, a bottom jet or full depth
            _, r, kk, yy, xx = hc
            s = speed3d(d, r)
            print(f'column at the fastest point (record {r}): speed bottom->top ' +
                  ' '.join(f'{v:.2f}' for v in s[:, yy, xx]))

        # wind stress over D1, daily mean and max of the box mean, whole month (to see if days 27-30 are a wind event)
        print('\n--- D1 box-mean wind stress by day (N/m2): mean, max of the 3-hourly values')
        if 'sustr' in d.variables and 'svstr' in d.variables:
            for day in range(1, m.DAYS + 1):
                rs = [r for r in range(len(t)) if day - 1 < t[r] - t0 <= day]
                w = [float(np.hypot(.5 * (np.ma.filled(d['sustr'][r], 0.)[1:-1, 1:] + np.ma.filled(d['sustr'][r], 0.)[1:-1, :-1]),
                                    .5 * (np.ma.filled(d['svstr'][r], 0.)[1:, 1:-1] + np.ma.filled(d['svstr'][r], 0.)[:-1, 1:-1]))[wet].mean())
                     for r in rs]
                print(f'day {day:2d}: {np.mean(w):.4f} {np.max(w):.4f}', flush=True)
        else:
            print('no sustr/svstr in the D1 history; 2D variables present: ' +
                  ' '.join(k for k, v in d.variables.items() if v.ndim == 3))
    if d0:
        d0[0].close()


if __name__ == '__main__':
    main()
PYEOF
echo "$(sha256sum ~/n11c_d1fast.py | cut -c1-16) (expected 24f3c6ba764eccde)"
cp ~/n11c_d1fast.py $W/
R12=$W/n12_d1nudge/runs/d1nudge/57898225; R11=$W/n11_month/runs/dt25/57820191
test -d $R12 && test -d $R11 || { echo "run folders missing"; exit 1; }
J=$(sbatch --parsable --job-name=ONEST_n12c --account=pi-foxmd --partition=batch --ntasks=1 --cpus-per-task=1 --mem=64G --time=02:00:00 \
    --output=$L/ONEST_n12c_%j.out --wrap="module purge; module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22; echo ===== N12 D1 Fix A; $PY -B $W/n11c_d1fast.py $R12 1 31; echo; echo ===== N11 dt25 for comparison; $PY -B $W/n11c_d1fast.py $R11 1 31")
echo "SUBMITTED n12c $J (about 30-60 min once started). Read the result with:"
echo "grep -E \"^(=====|run |D1 grid|day|TOTAL|column|---|[0-9 ][0-9]\\.[0-9][0-9] )\" $L/ONEST_n12c_$J.out | cut -c1-500"
