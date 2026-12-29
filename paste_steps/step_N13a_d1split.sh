#!/bin/bash
# Step N13a: the two halves of Fix A on D1 (tracers only, momentum only), one July month each, then a comparison job
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
cat > ~/n13_d1split.py <<'PYEOF'
#!/usr/bin/env python3
"""Online nesting step N13: which half of Fix A does D1 need, the tracer nudging or the momentum nudging?

    PY -B n13_d1split.py submit      login node: configs and job scripts only, then queues two month runs and a
                                     comparison job after them (all analysis runs in batch jobs)
    PY -B n13_d1split.py check RUN   (end of each run, inside the run job) checks and the daily current table
    PY -B n13_d1split.py compare     (batch job) each run against N11 dt25, verdict by the rule below
    PY -B n13_d1split.py status      login node, reads logs and small text files only

Why. D1 nudg_cof is TauT_in TauT_out TauM_in TauM_out in days.
  N11 dt25  1 / 360 / 3 / 360 (original): surface jet next to the SOUTH edge on days 27-30 (up to 2.09 m/s, top ~10
            levels, calm wind, parent 0.6 m/s there).
  N12       0.0833 / 1 / 0.0833 / 1 (Fix A on both): the south jet is gone and D1 follows D0 better, but a fixed
            NEAR-BOTTOM jet sits 4-8 cells inside the NORTH edge at 38.805E 22.733N (s-levels 0-1, ~430 m deep,
            surface only 0.2-0.3 m/s, parent 0.13-0.33 m/s there) from day 3 to day 31, above 1.5 m/s on days 11-14.
A surface jet at an edge in calm weather points at density (tracer) fronts building up where tracers leaving D1 are
hardly nudged (360 days); a bottom jet pinned inside the edge points at the momentum nudging forcing the parent's
velocities onto the child's own topography. N11 (neither) and N12 (both) are two corners of a 2 x 2 test; this step
runs the other two, so each half is seen on its own:
  tnudge   0.0833 / 1 / 3 / 360    Fix A for tracers only, momentum as N11
  mnudge   1 / 360 / 0.0833 / 1    Fix A for momentum only, tracers as N11
Both are N11 dt25 otherwise (D2 2.5 s, same build, layout, forcing, D0 restart, 31 days of July 2024).

Pass rule, fixed before the runs (the N12 rule). A variant passes only if
  (1) it finishes 31 days with no D1 or D2 cell > 1.5 m/s after hour 12;
  (2) D1 follows its parent at least as well as in N11 dt25 (rms over the month of the D1-minus-D0 box-mean surface
      temperature and sea level over the D1 footprint no larger than N11 dt25 plus 10 %);
  (3) D2 follows D1 within 1 cm rms (box-mean sea level).
If both pass, the one with the smaller D1-minus-D0 box SST rms is adopted. If neither passes, the original nudging
stays and the next step targets the jet that remains. Everything is written under WORK/ONLINE_NEST_R1/n13_d1split.
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

HOME = Path('/ibex/project/c2383/CROCO_SETUP/WORK/ONLINE_NEST_R1')
sys.path.insert(0, str(HOME))
import n3_smoke as n3  # noqa: E402
import n6_mix as n6  # noqa: E402
import n11_month as m  # noqa: E402
import n12_d1nudge as n12  # noqa: E402

N13 = HOME / 'n13_d1split'
RUNS = {'tnudge': '0.0833   1.   3.   360.', 'mnudge': '1.   360.   0.0833   1.'}
ORIGINAL = ['1.', '360.', '3.', '360.']


def configs():
    src = m.N11 / 'cfg/dt25'
    for name, nud in RUNS.items():
        d = N13 / 'cfg' / name
        d.mkdir(parents=True, exist_ok=True)
        for f in ('GRIDS', 'EXEFILE', 'AGRIF_FixedGrids.in', 'croco.in', 'croco.in.2'):
            shutil.copyfile(src / f, d / f)
        lines = (src / 'croco.in.1').read_text().split('\n')
        old = n3.block(lines, 'nudg_cof:', [nud])
        n3.req(old[0].split() == ORIGINAL, f'unexpected D1 nudg_cof in N11 dt25: {old[0]}')
        (d / 'croco.in.1').write_text('\n'.join(lines))
        print(f'{name}: D1 nudg_cof {old[0]} -> {nud}; everything else copied from n11_month/cfg/dt25', flush=True)


def check(rd):
    m.check(rd)


def compare():
    import contextlib
    import io
    import n8_nudge as n8
    j = json.loads((N13 / 'jobs.json').read_text())
    ref = n12.ref_run()
    b = n12.d1_vs_d0(ref)
    print(f'N11 dt25 : D1-D0 box SST rms {b["sst_rms"]:.4f} C, box sea level rms {b["zeta_rms"]:.4f} m (reference)', flush=True)
    verdict, sst = {}, {}
    for name in RUNS:
        rd = N13 / 'runs' / name / j[name]
        res = rd / 'EVIDENCE/result.txt'
        log = N13 / 'logs' / f'ONEST_n13{name}_{j[name]}.out'
        fast = [x for x in log.read_text(errors='replace').splitlines() if x.startswith('FAST_CELLS_AFTER_12H=')] if log.exists() else []
        done = res.exists() and 'status=0' in res.read_text()
        v = {'1_no_fast_cells': bool(done and fast and fast[-1].split('=')[1] == '0')}
        print(f'{name}: {res.read_text().strip() if res.exists() else "no result"}; {fast[-1] if fast else "no daily table"}', flush=True)
        if done:
            a = n12.d1_vs_d0(rd)
            sst[name] = a['sst_rms']
            print(f'{name:9s}: D1-D0 box SST rms {a["sst_rms"]:.4f} C (mean {a["sst_mean"]:+.4f}), box sea level rms '
                  f'{a["zeta_rms"]:.4f} m (mean {a["zeta_mean"]:+.4f})', flush=True)
            v['2_D1_follows_D0'] = a['sst_rms'] <= 1.1 * b['sst_rms'] and a['zeta_rms'] <= 1.1 * b['zeta_rms']
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                n8.zeta_vs_d1(rd)
            last = buf.getvalue().strip().splitlines()[-1]
            print(f'{name:9s}: D2 vs D1 {last}', flush=True)
            v['3_D2_follows_D1'] = float(last.split('rms difference ')[1].split()[0]) < 0.01
        v['PASS'] = all(v.values()) and len(v) == 3
        verdict[name] = v
    passed = [n for n in RUNS if verdict[n]['PASS']]
    choice = min(passed, key=lambda n: sst[n]) if passed else 'none (keep the original D1 nudging)'
    print('VERDICT ' + json.dumps(verdict) + f' -> adopt: {choice}', flush=True)


COMPARE = m.COMPARE.replace('ONEST_n11compare', 'ONEST_n13compare').replace('@N11@', '@N13@')


def submit():
    js = N13 / 'jobs.json'
    n3.req(not js.exists(), f'{js} exists: already submitted (use the status step)')
    n3.req((n12.ref_run() / 'EVIDENCE/result.txt').exists(), 'N11 dt25 result missing')
    n3.req((HOME / 'n12_d1nudge.py').exists(), 'n12_d1nudge.py missing in the work folder')
    nb = m.n8_nb()
    print(f'forcing and D0 restart folder (from N8): {nb}', flush=True)
    (N13 / 'logs').mkdir(parents=True, exist_ok=True)
    configs()
    me = HOME / 'n13_d1split.py'
    shutil.copyfile(Path(__file__).resolve(), me)
    run = (n6.RUN.replace('@N6@', '@N13@').replace('--time=05:00:00', f'--time={m.WALL}')
           .replace('One N6 run: 1 model day', 'One N13 run: 31 model days'))
    n3.req(f'--time={m.WALL}' in run and 'NB=@NB@' in run, 'run template changed')

    def render(t):
        return (t.replace('@N13@', str(N13)).replace('@N3@', str(m.N3)).replace('@NB@', str(nb))
                .replace('@MODULES@', m.MODULES).replace('@PY@', str(m.PY)).replace('@ME@', str(me)))
    for name, t in (('run.slurm', run), ('compare.slurm', COMPARE)):
        (N13 / name).write_text(render(t))
        r = subprocess.run(['bash', '-n', str(N13 / name)], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'{name}: {r.stderr}')
        n3.req('@' not in (N13 / name).read_text(), f'{name}: unreplaced placeholder')

    def sb(*a):
        r = subprocess.run(['sbatch', '--parsable', *a], capture_output=True, text=True)
        n3.req(r.returncode == 0, f'sbatch {a}: {r.stderr}')
        return r.stdout.strip().split(';')[0]
    jobs = {name: sb(f'--job-name=ONEST_n13{name}', str(N13 / 'run.slurm'), name) for name in RUNS}
    jobs['compare'] = sb('--dependency=afterany:' + ':'.join(jobs[n] for n in RUNS), str(N13 / 'compare.slurm'))
    js.write_text(json.dumps(jobs))
    print('SUBMITTED', ' '.join(f'{k} {v}' for k, v in jobs.items()),
          '(31 model days each, about 25 h of wall time once started; compare after both)')


def status():
    """Login node: reads logs and small text files only."""
    js = N13 / 'jobs.json'
    n3.req(js.exists(), 'not submitted yet')
    j = json.loads(js.read_text())
    n3.sh(f'sacct -j {",".join(j.values())} -X -n -o JobID,JobName%22,State,Elapsed,ExitCode,NodeList%16')
    for name in RUNS:
        rd = N13 / 'runs' / name / j[name]
        print(f'\n===== {name} (job {j[name]})')
        if (rd / 'EVIDENCE/result.txt').exists():
            n3.sh(f'cat {rd}/EVIDENCE/result.txt; grep -n -E "BLOW|VMAX|IINT" {rd}/croco.out | head -4', 6)
            n3.sh(f'sed -n "/--- daily currents/,\\$p" {N13}/logs/ONEST_n13{name}_{j[name]}.out', 40)
        elif (rd / 'croco.out').exists():
            n3.sh(f'grep -E "^ +[0-9]+ +[0-9.]+ " {rd}/croco.out | tail -1', 2)
            print('(second number = model time in days; 8948.0 is 1 July, 8979.0 the end)')
        else:
            print('not started')
    f = N13 / 'logs' / f'ONEST_n13compare_{j["compare"]}.out'
    print('\n===== comparison against N11 dt25')
    if f.exists():
        n3.sh(f'grep -E "^(tnudge|mnudge|N11|VERDICT)" {f} | cut -c1-500', 30)
    else:
        print('not run yet (it starts when both runs have ended)')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'status'
    if cmd == 'check':
        check(sys.argv[2])
    else:
        {'submit': submit, 'compare': compare, 'status': status}[cmd]()
PYEOF
echo "$(sha256sum ~/n13_d1split.py | cut -c1-16) (expected aa660855912b4d9e)"
cd ~ && $PY -B ~/n13_d1split.py submit 2>&1 | cut -c1-400
