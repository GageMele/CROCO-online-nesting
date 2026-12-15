#!/bin/bash
# Step N12a: July 2024 month run with Fix A nudging on D1 (N11 dt25 otherwise), then a comparison job (all analysis in batch jobs)
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n12_d1nudge.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting step N12: does the D2 boundary fix (Fix A nudging) also remove the D1 south-edge jet of N11?

    PY -B n12_d1nudge.py submit      login node: config and job scripts only, then queues one month run and a
                                     comparison job after it (all analysis runs in batch jobs)
    PY -B n12_d1nudge.py check RUN   (end of the run, inside the run job) checks and the daily current table
    PY -B n12_d1nudge.py compare     (batch job) against N11 dt25, verdict by the rule below
    PY -B n12_d1nudge.py status      login node, reads logs and small text files only

Why: in both N11 month runs D1 grew a surface jet (up to 2.09 m/s, top ~10 of 32 levels, up to 8000 cells) on days
27-30, within about 8 km (1-40 cells) of D1's southern open edge, at 38.74E 21.85-21.91N, while the parent D0 had
0.6 m/s at the same place and at most 1.15 m/s anywhere over D1, and the wind was the calmest of the month
(0.009 N/m2). That is the same signature as the D2 jets of N7 (surface, weak wind, next to an open edge, far faster
than the parent), which Fix A removed on D2 (N8; offline croco-child-d2): nudging 2 h on inflow / 1 day on outflow
instead of 1/360 and 3/360 days with Orlanski radiation. D1 still has the weak 1/360, 3/360 nudging.

The run is N11 dt25 (D2 2.5 s, adopted) with one change: D1 nudg_cof 0.0833 1. 0.0833 1. (Fix A, as D2 has).
Same build, layout, forcing, D0 restart and 31 days of July 2024; history D0 daily, D1 and D2 every 3 h.

Pass rule, fixed before the run. Fix A is adopted on D1 only if
  (1) the run finishes 31 days with no D1 or D2 cell > 1.5 m/s after hour 12;
  (2) D1 follows its parent at least as well as in N11 dt25: the rms over the month (daily records) of the D1-minus-D0
      difference of box-mean surface temperature and of box-mean sea level, over the D1 footprint, is no larger than
      in N11 dt25 plus 10 %;
  (3) D2 still follows D1: D2 vs D1 box-mean sea level within 1 cm rms.
Printed for information: the change of the D1 monthly-mean surface temperature and surface speed away from the edges
(more than 50 cells in), so any effect of stronger edge nudging on the interior is visible.
Everything is written under WORK/ONLINE_NEST_R1/n12_d1nudge.
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HOME = Path('/ibex/project/c2383/CROCO_SETUP/WORK/ONLINE_NEST_R1')
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n5_fix as n5  # noqa: E402
import n6_mix as n6  # noqa: E402
import n11_month as m  # noqa: E402
import n11c_d1fast as c  # noqa: E402

N12 = HOME / 'n12_d1nudge'
NAME = 'd1nudge'
NUDGE = '0.0833   1.   0.0833   1.'
INTERIOR = 50          # cells from the edge beyond which D1 counts as interior for the information lines


def ref_run():
    """N11 dt25: the reference run (same setup without the D1 change)."""
    return m.N11 / 'runs/dt25' / json.loads((m.N11 / 'jobs.json').read_text())['dt25']


def configs():
    src, d = m.N11 / 'cfg/dt25', N12 / 'cfg' / NAME
    d.mkdir(parents=True, exist_ok=True)
    for f in ('GRIDS', 'EXEFILE', 'AGRIF_FixedGrids.in', 'croco.in', 'croco.in.2'):
        shutil.copyfile(src / f, d / f)
    lines = (src / 'croco.in.1').read_text().split('\n')
    old = n3.block(lines, 'nudg_cof:', [NUDGE])
    (d / 'croco.in.1').write_text('\n'.join(lines))
    print(f'{NAME}: D1 nudg_cof {old[0]} -> {NUDGE}; everything else copied from n11_month/cfg/dt25', flush=True)
    r = subprocess.run(['diff', str(src / 'croco.in.1'), str(d / 'croco.in.1')], capture_output=True, text=True)
    print(r.stdout.rstrip(), flush=True)


def check(rd):
    m.check(rd)


# ---------------------------------------------------------------- comparison (batch job)
def d1_vs_d0(rd):
    """Per daily D0 record: D1 box-mean SST and sea level minus D0's over the D1 footprint; rms over the month."""
    from netCDF4 import Dataset
    g0, g1 = n3.grid(rd / 'CROCO_FILES/croco_grd.nc'), n3.grid(rd / 'CROCO_FILES/croco_grd.nc.1')
    box = ((g0['lon_rho'] >= g1['lon_rho'].min()) & (g0['lon_rho'] <= g1['lon_rho'].max()) &
           (g0['lat_rho'] >= g1['lat_rho'].min()) & (g0['lat_rho'] <= g1['lat_rho'].max()) & (g0['mask_rho'] > 0))
    w1 = g1['mask_rho'] > 0
    ds, dz = [], []
    with Dataset(rd / 'croco_his.nc') as d0, Dataset(rd / 'croco_his.nc.1') as d1:
        t0, t1 = c.tvar(d0), c.tvar(d1)
        for r0 in range(1, len(t0)):
            r1 = int(np.argmin(np.abs(t1 - t0[r0])))
            if abs(t1[r1] - t0[r0]) > 1e-3:
                continue
            ds.append(float(np.ma.filled(d1['temp'][r1, -1], 0.)[w1].mean() - np.ma.filled(d0['temp'][r0, -1], 0.)[box].mean()))
            dz.append(float(np.ma.filled(d1['zeta'][r1], 0.)[w1].mean() - np.ma.filled(d0['zeta'][r0], 0.)[box].mean()))
    ds, dz = np.array(ds), np.array(dz)
    return {'n': len(ds), 'sst_rms': float(np.sqrt(np.mean(ds ** 2))), 'sst_mean': float(ds.mean()),
            'zeta_rms': float(np.sqrt(np.mean(dz ** 2))), 'zeta_mean': float(dz.mean())}


def monthly_d1(rd):
    """D1 monthly-mean surface temperature and surface speed (records 1..end)."""
    from netCDF4 import Dataset
    with Dataset(rd / 'croco_his.nc.1') as d:
        n = d.dimensions['time'].size
        sst, sp = 0., 0.
        for r in range(1, n):
            sst = sst + np.ma.filled(d['temp'][r, -1], 0.)[1:-1, 1:-1]
            sp = sp + c.speed3d(d, r)[-1]
    return sst / (n - 1), sp / (n - 1)


def compare():
    import contextlib
    import io
    j = json.loads((N12 / 'jobs.json').read_text())
    rd, ref = N12 / 'runs' / NAME / j[NAME], ref_run()
    verdict = {}
    res = rd / 'EVIDENCE/result.txt'
    log = N12 / 'logs' / f'ONEST_n12{NAME}_{j[NAME]}.out'
    fast = [x for x in log.read_text(errors='replace').splitlines() if x.startswith('FAST_CELLS_AFTER_12H=')] if log.exists() else []
    done = res.exists() and 'status=0' in res.read_text()
    verdict['1_finished_no_fast_cells'] = bool(done and fast and fast[-1].split('=')[1] == '0')
    print(f'{NAME}: {res.read_text().strip() if res.exists() else "no result"}; {fast[-1] if fast else "no daily table"}', flush=True)
    if not done:
        print('VERDICT ' + json.dumps(verdict) + ' -> the run did not finish; nothing more to compare', flush=True)
        return
    a, b = d1_vs_d0(rd), d1_vs_d0(ref)
    print(f'--- D1 minus D0 over the D1 footprint, daily records ({a["n"]} / {b["n"]}):')
    for name, x in ((NAME, a), ('N11 dt25', b)):
        print(f'{name:9s}: box SST rms {x["sst_rms"]:.4f} C (mean {x["sst_mean"]:+.4f}), box sea level rms {x["zeta_rms"]:.4f} m '
              f'(mean {x["zeta_mean"]:+.4f})', flush=True)
    verdict['2_D1_follows_D0'] = a['sst_rms'] <= 1.1 * b['sst_rms'] and a['zeta_rms'] <= 1.1 * b['zeta_rms']
    import n8_nudge as n8
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        n8.zeta_vs_d1(rd)
    last = buf.getvalue().strip().splitlines()[-1]
    print(f'D2 vs D1: {last}', flush=True)
    verdict['3_D2_follows_D1'] = float(last.split('rms difference ')[1].split()[0]) < 0.01
    g = n3.grid(rd / 'CROCO_FILES/croco_grd.nc.1')
    inner = ((g['mask_rho'] > 0) & (n5.edge_dist(g['h'].shape) > INTERIOR))[1:-1, 1:-1]
    (sa, pa), (sb, pb) = monthly_d1(rd), monthly_d1(ref)
    print(f'--- information: D1 monthly mean, {NAME} minus N11 dt25, more than {INTERIOR} cells from the edges: '
          f'SST rms {np.sqrt(np.mean((sa - sb)[inner] ** 2)):.4f} C (mean {(sa - sb)[inner].mean():+.4f}), surface speed rms '
          f'{np.sqrt(np.mean((pa - pb)[inner] ** 2)):.4f} m/s (mean {(pa - pb)[inner].mean():+.4f}); '
          f'monthly-mean surface speed max: {NAME} {pa[inner].max():.2f}, N11 dt25 {pb[inner].max():.2f} m/s', flush=True)
    verdict['PASS_D1_fixA'] = all(verdict.values())
    print('VERDICT ' + json.dumps(verdict), flush=True)


COMPARE = m.COMPARE.replace('ONEST_n11compare', 'ONEST_n12compare').replace('@N11@', '@N12@')


# ---------------------------------------------------------------- queue
def submit():
    js = N12 / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    n3.req((ref_run() / 'EVIDENCE/result.txt').exists(), 'N11 dt25 result missing')
    nb = m.n8_nb()
    print(f'forcing and D0 restart folder (from N8): {nb}', flush=True)
    (N12 / 'logs').mkdir(parents=True, exist_ok=True)
    configs()
    me = HOME / 'n12_d1nudge.py'
    shutil.copyfile(Path(__file__).resolve(), me)
    run = (n6.RUN.replace('@N6@', '@N12@').replace('--time=05:00:00', f'--time={m.WALL}')
           .replace('One N6 run: 1 model day', 'One N12 run: 31 model days'))
    n3.req(f'--time={m.WALL}' in run and 'NB=@NB@' in run, 'run template changed')

    def render(t):
        return (t.replace('@N12@', str(N12)).replace('@N3@', str(m.N3)).replace('@NB@', str(nb))
                .replace('@MODULES@', m.MODULES).replace('@PY@', str(m.PY)).replace('@ME@', str(me)))
    for name, t in (('run.slurm', run), ('compare.slurm', COMPARE)):
        (N12 / name).write_text(render(t))
        r = subprocess.run(['bash', '-n', str(N12 / name)], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'{name}: {r.stderr}')
        n3.req('@' not in (N12 / name).read_text(), f'{name}: unreplaced placeholder')

    def sb(*a):
        r = subprocess.run(['sbatch', '--parsable', *a], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'sbatch {a}: {r.stderr}')
        return r.stdout.strip().split(';')[0]
    jobs = {NAME: sb(f'--job-name=ONEST_n12{NAME}', str(N12 / 'run.slurm'), NAME)}
    jobs['compare'] = sb(f'--dependency=afterany:{jobs[NAME]}', str(N12 / 'compare.slurm'))
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', ' '.join(f'{k} {v}' for k, v in jobs.items()),
          '(31 model days, about 25 h of wall time once started; compare after it)')


def status():
    """Login node: reads logs and small text files only."""
    js = N12 / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    n3.sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%22,State,Elapsed,ExitCode,NodeList%16')
    rd = N12 / 'runs' / NAME / j[NAME]
    print(f'\n===== {NAME} (job {j[NAME]})')
    if (rd / 'EVIDENCE/result.txt').exists():
        n3.sh(f'cat {rd}/EVIDENCE/result.txt; grep -n -E "BLOW|VMAX|IINT" {rd}/croco.out | head -4', 6)
        n3.sh(f'sed -n "/--- daily currents/,\\$p" {N12}/logs/ONEST_n12{NAME}_{j[NAME]}.out', 40)
    elif (rd / 'croco.out').exists():
        n3.sh(f'grep -E "^ +[0-9]+ +[0-9.]+ " {rd}/croco.out | tail -1', 2)
        print('(second number = model time in days; 8948.0 is 1 July, 8979.0 the end)')
    else:
        print('not started')
    f = N12 / 'logs' / f'ONEST_n12compare_{j["compare"]}.out'
    print('\n===== comparison against N11 dt25')
    if f.exists():
        n3.sh(f'grep -E "^({NAME}|N11|D2|---|VERDICT)" {f} | cut -c1-500', 30)
    else:
        print('not run yet (it starts when the run has ended)')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'compare': compare, 'status': status}[cmd]()
PYEOF
echo "$(sha256sum ~/n12_d1nudge.py | cut -c1-16) (expected 976e784e269ea5b2)"
test -e $P/WORK/ONLINE_NEST_R1/n11c_d1fast.py || { echo "n11c_d1fast.py missing in the work folder (from step N11c)"; exit 1; }
cd ~ && $PY -B ~/n12_d1nudge.py submit 2>&1 | cut -c1-400
