# Paste steps

The exact shell blocks pasted on the Ibex login node. Each is safe to paste whole; the
output is pasted back into the project thread for review.

## How Gage runs a step (give these exact lines with every new step)

On the PC, in PowerShell (files downloaded to `Downloads`):

```
scp $HOME\Downloads\step_XX.sh meleg@ilogin.ibex.kaust.edu.sa:~/
ssh meleg@ilogin.ibex.kaust.edu.sa
```

On Ibex:

```
cd ~
sed -i 's/\r$//' step_XX.sh
bash step_XX.sh
```

| Step | File | Status | What |
|---|---|---|---|
| N1 | [step_N1_inventory.sh](step_N1_inventory.sh) | done 30 Nov | Writes `~/n1_inventory.py` (hash-checked) and runs it. Read-only; the full output is also saved to `~/n1_inventory_out.txt` |
| N2 | [step_N2_grids.sh](step_N2_grids.sh) | done 30 Nov (v1 grids) | Writes `~/n2_grids.py` (hash-checked), runs `check` (read-only source and start-state answers, saved to `~/n2_check_out.txt`), then `submit` (queues one 1-core grid job, ~10 min, writes only under `WORK/ONLINE_NEST_R1`). Pasting again only refuses to resubmit |
| N2b | [step_N2b_grid_status.sh](step_N2b_grid_status.sh) | done | v1 grid job state, review numbers, `AGRIF_FixedGrids.in`, zoom.F child initialisation. Read-only |
| N2c | [step_N2c_pytools_agrif_code.sh](step_N2c_pytools_agrif_code.sh) | done | Prints the croco_pytools AGRIF index and hmin code. Read-only |
| N2d | [step_N2d_grids_v2.sh](step_N2d_grids_v2.sh) | done 1 Dec (job 56838838; the first job 56774416 failed on a read-only copied file) | Writes `~/n2_grids_v2.py` (hash-checked), queues one 1-core job (~10 min), waits for it and runs N2e. Builds D1/D2 v2 in `ONLINE_NEST_R1/grids_v2` with a one-line-patched pytools copy in `ONLINE_NEST_R1/pytools_hmin`. v1 `grids/` is left as is. Pasting again only refuses to resubmit |
| N2e | [step_N2e_grids_v2_status.sh](step_N2e_grids_v2_status.sh) | repeatable | v2 job state, the patched pytools lines, review numbers, layouts, `AGRIF_FixedGrids.in`. Read-only |

The Python inside each step is identical to the file in [`../scripts/`](../scripts/).
| N3 | [step_N3_smoke.sh](step_N3_smoke.sh) | done (2nd version: first try 56841313-15 stopped on the cppdefs.h order and missing s-levels in the restart; pasting again sets that try aside) | Writes `~/n3_smoke.py` (hash-checked); checks the nb32 July 2024 start, prints the R4 keys and the source lines on child forcing; queues the AGRIF build (8 cores, up to 2 h), the child-inputs job (1 core) and the 2-hour smoke run (96 ranks, one Turin node) after both. Writes only under `ONLINE_NEST_R1/n3_smoke` |
| N3b | [step_N3b_smoke_status.sh](step_N3b_smoke_status.sh) | done | Waits until the three N3 jobs are done, then prints the build, inputs and run results. Read-only |
| N3c | [step_N3c_variants.sh](step_N3c_variants.sh) | done | Writes `~/n3c_variants.py` (hash-checked); prints D2 depths and mask around the blow-up cell; queues three 2-hour runs with the N3 executable and inputs: D2 dt 1.67 s, D2 NDTFAST 45, and D0 > D1 only (96 ranks each, one Turin node each). Writes only under `ONLINE_NEST_R1/n3_smoke/variants` |
| N3d | [step_N3d_variants_status.sh](step_N3d_variants_status.sh) | done | Waits until the three N3c runs are done, then prints result, check and last energy lines of each. Read-only |
| N3e | [step_N3e_day.sh](step_N3e_day.sh) | done | Writes `~/n3e_day.py` (hash-checked); prints where and when the fastest currents occur in the stable N3c run (d2dt167); queues two 1-model-day runs (96 ranks, one Turin node each, up to 4 h): D1 dt 5 s / D2 1.67 s, and D1 dt 10 s / D2 1.67 s. Writes only under `ONLINE_NEST_R1/n3_smoke/day1` |
| N3f | [step_N3f_day_status.sh](step_N3f_day_status.sh) | done | Waits until the two N3e runs are done, then prints result, check, energy lines and the hourly fastest currents. Read-only |
| N4a | [step_N4a_builds.sh](step_N4a_builds.sh) | done (all 7 built, 2 min each) | Writes `~/n4_bench.py` (hash-checked); queues 7 AGRIF builds, one per MPI layout (8x6, 8x12, 6x16, 4x24, 12x16, 16x12, 8x24; 12x8 is the N3 build), 8 cores each. Only a final SPLITTING override differs from the N3 source; the compiled macros are checked. Writes only under `ONLINE_NEST_R1/n4_bench` |
| N4b | [step_N4b_builds_status.sh](step_N4b_builds_status.sh) | done | Waits until the N4a builds are done, then shows which built. Read-only |
| N4c | [step_N4c_timing.sh](step_N4c_timing.sh) | done (8 of 11 ran; the three 192-rank whole-node runs still queued) | Updates `~/n4_bench.py` (hash-checked); prints a D2-against-D1 surface-current check of the 1-day run and the D1 depths at its boundary jet; queues 11 timing runs of 1 model hour (history off): 12x8 and 8x12 twice, 6x16, 4x24 (96 ranks, 1 node), 8x6 (48), 12x16, 16x12, 8x24 (192 ranks on one whole node), 12x16 on 2 nodes x 96. Writes only under `ONLINE_NEST_R1/n4_bench` |
| N4d | [step_N4d_timing_status.sh](step_N4d_timing_status.sh) | repeatable | Waits for the timing runs, then prints the table: seconds and core-hours per model day, and a fingerprint of the last energy lines (equal fingerprints = same answer). Read-only |
| N4e | [step_N4e_repeats.sh](step_N4e_repeats.sh) | ready | Updates `~/n4_bench.py` (hash-checked); prints the D2 surface check again; builds 3x32 and 2x48; queues 3 more 1-hour runs of 4x24, 8x12, 12x8, 6x16, 3x32, 2x48 (96 ranks, shared node; each records the node load and other jobs on the node) and one whole-node 96-rank run of 4x24 and 8x12 |
| N4f | [step_N4f_table.sh](step_N4f_table.sh) | repeatable | Prints the timing table now, without waiting: every run, then per layout the fastest and median. Read-only |
| N5a | [step_N5a_fix.sh](step_N5a_fix.sh) | ready | Writes `~/n5_fix.py` (hash-checked); prints how far D1/D2 edge depths differ from the parent and the slope factors (rx0, rx1) at the fast cells of the N3e day run; queues an inputs job (blended and smoothed child grids, new child initial files) and four 1-day runs (4x24, 96 ranks): stronger sponges, edge blend, edge blend + D2 rx0 0.12, both. Writes only under `ONLINE_NEST_R1/n5_fix` |
| N5b | [step_N5b_fix_status.sh](step_N5b_fix_status.sh) | repeatable | Prints job states, the new-grid report and the hourly fastest currents of each run next to the N3e baseline, without waiting. Read-only |
| N5c | [step_N5c_diag.sh](step_N5c_diag.sh) | once, a few minutes | Checks whether the child sponge settings took effect (CROCO log lines, compiled keys, croco.in.2) and describes, hour by hour, where and how the D2 surface jets start in the blendsm run. Read-only |
| N6a | [step_N6a_mix.sh](step_N6a_mix.sh) | once | Builds the 4x24 executable with UV_VIS2 and queues four 1-day runs on the blendsm grids: akv (background vertical mixing), visc (lateral viscosity D1 10, D2 2 m2/s), visc_hi (20 / 5), visc_akv. Writes only under n6_mix |
| N6b | [step_N6b_mix_status.sh](step_N6b_mix_status.sh) | repeatable | Job states and hourly fastest currents of each N6 run next to the N5 blendsm run, without waiting. Read-only |
| N7a | [step_N7a_3day.sh](step_N7a_3day.sh) | once | One 3-model-day run with the N6 visc setup, history every 3 h, restart at the end. Writes only under n7_3day |
| N7b | [step_N7b_3day_status.sh](step_N7b_3day_status.sh) | repeatable | Job state, checks and the 3-hourly current summary of the N7 run. Read-only |
| N8a | [step_N8a_nudge.sh](step_N8a_nudge.sh) | once | Prints how CROCO read the D2 boundary settings in N7 and D2 vs D1 box-mean sea level, then queues two 3-day runs with the offline Fix A nudging on D2 (nudge: with viscosity; nudge_novisc: without). Writes only under n8_nudge |
| N8b | [step_N8b_nudge_status.sh](step_N8b_nudge_status.sh) | repeatable | Job states, current summaries and D2 vs D1 sea level of the N8 runs. Read-only |
| N9a | [step_N9a_bio.sh](step_N9a_bio.sh) | once, after the NPZD work has made the July 2024 D0 bio files | Checks the D0 bio start and boundary files, then queues the AGRIF NPZD build (N6 source plus the D0 G3k biology), the child bio initial files and one 3-day run on the N8 setup. Writes only under n9_bio |
| N9b | [step_N9b_bio_status.sh](step_N9b_bio_status.sh) | repeatable | Build and inputs logs, run state, bio tracer checks on all grids, physics vs N8 and cost. Read-only |
| N9c | [step_N9c_neg.sh](step_N9c_neg.sh) | once, a 5-minute batch job | Where the small N9 bio negatives are: count, edge distance, s-level, depth and worst points per grid. Read-only |
| N10a | [step_N10a_dt.sh](step_N10a_dt.sh) | once | Time-step test: an 8x12 UV_VIS2 build (layout-noise reference), five 3-day runs (noise8x12, d1dt10, d2dt25, d1dt10_d2dt2, d1dt10_d2dt25) and a comparison job against N8 with a pass rule fixed in advance. Writes only under n10_dt |
| N10b | [step_N10b_dt_status.sh](step_N10b_dt_status.sh) | repeatable | Job states, timings, current summaries and the comparison table. Reads logs only |
| N11a | [step_N11a_month.sh](step_N11a_month.sh) | once | Month check: July 2024 at D2 1.67 s and D2 2.5 s side by side (same build, layout, forcing and restart as N8), then a comparison job with a pass rule fixed in advance. Checks the batch time limit first |
| N11b | [step_N11b_month_status.sh](step_N11b_month_status.sh) | repeatable | Job states, progress, daily current tables and the comparison verdict. Reads logs only |
| N11c | [step_N11c_fast.sh](step_N11c_fast.sh) | once | One batch job: reruns the N11 comparison so parts 2-4 run (both runs had the same D1 fast cells), then locates the D1 fast cells of days 27-30 (edge zone or interior, levels, depths) next to the parent D0 and the wind stress |
| N12a | [step_N12a_d1nudge.sh](step_N12a_d1nudge.sh) | once | July 2024 month run with Fix A nudging (2 h in / 1 day out) on D1, N11 dt25 otherwise, then a comparison job with a pass rule fixed in advance |
| N12b | [step_N12b_d1nudge_status.sh](step_N12b_d1nudge_status.sh) | repeatable | Job states, progress, daily current table and the comparison with N11 dt25. Reads logs only |
| N12c | [step_N12c_fast.sh](step_N12c_fast.sh) | once | One batch job: the fast-cell locator (n11c_d1fast.py, now taking a run folder and day window) over all 31 days of the N12 run and of N11 dt25, with the fastest D1 current of each day, where it sits, and the wind |
| N13a | [step_N13a_d1split.sh](step_N13a_d1split.sh) | once | The two halves of Fix A on D1, one July month each: tracers only (tnudge) and momentum only (mnudge); with N11 (neither) and N12 (both) this completes a 2 x 2 test. Comparison with a pass rule fixed in advance |
| N13b | [step_N13b_d1split_status.sh](step_N13b_d1split_status.sh) | repeatable | Job states, progress, daily current tables and the comparison. Reads logs only |
