# CROCO online nesting: D0 > D1 > D2 (AGRIF)

One CROCO run with three nested grids around the KAUST reefs and Al Fahal reef, central
Red Sea: D0 (~1 km, the parent), D1 (~200 m) and D2 (~40 m), each on its newest
remove-restore multibeam bathymetry, coupled online with AGRIF. First goal: find the
best CPU count and MPI layout on Ibex.

- [Plan and design](docs/PLAN.md)
- **[Recommended setup, cost and production plan](docs/RECOMMENDATION.md)** (10 Dec 2026)
- [Paste steps](paste_steps/README.md): the exact blocks pasted on the Ibex login node
- Related: [croco-parent-D0](https://github.com/GageMele/croco-parent-D0) (D0 and offline D1),
  [croco-child-D2](https://github.com/GageMele/croco-child-D2) (offline D2),
  [croco-skeleton](https://github.com/GageMele/croco-skeleton) (shared workflow)

Work folder on Ibex: `/ibex/project/c2383/CROCO_SETUP/WORK/ONLINE_NEST_R1`.

## Status

| Date | Step | State |
|---|---|---|
| 30 Nov 2026 | N1 inventory | done: [findings](docs/N1_FINDINGS.md) |
| 30 Nov 2026 | N2 AGRIF source checks + D1/D2 AGRIF grids (v1) | done: pytools moved the D2 box 1 km south and raised hmin to 9.6 m |
| 1 Dec 2026 | N2d D1/D2 grids v2 | done: D1 360 × 505, D2 260 × 420 covering the requested box, hmin 5 m |
| 1 Dec 2026 | N3 AGRIF build, child initial files, 2-hour smoke run | build and inputs OK; run 56845973 reached 51 model minutes, then D2 blew up (STEP2D, 107 m/s near 38.92 E 22.20 N) |
| 2 Dec 2026 | N3c three 2-hour variants | D2 dt 1.67 s (time refinement 3) stable, 552 s wall for 2 h at 96 ranks (6623 s per model day with 15-min output); D0 > D1 only stable, 3446 s per model day; D2 NDTFAST 45 crashed at the first step (malloc error, dropped). D1 max speed 2.95 m/s, D2 2.69 m/s |
| 2 Dec 2026 | N3e two 1-day runs | D1 dt 5 s / D2 dt 1.67 s: stable for 1 model day, 8445 s wall per model day at 96 ranks (12x8, hourly output). D1 start-up transient fades (cells > 1.5 m/s: 2551 at hour 2, about 40 from hour 9) but a 2 m/s bottom jet stays 1 cell inside D1 near 38.80 E 22.74 N. D2 surface currents > 1.5 m/s grow again from hour 19 (1.8k to 23k cells by hour 24, max 2.7 m/s). D1 dt 10 s blew up after 84 model minutes (D1 101 m/s) |
| 2 Dec 2026 | N4a MPI layout builds | all 7 built (8x6, 8x12, 6x16, 4x24, 12x16, 16x12, 8x24) |
| 3 Dec 2026 | N4c timing runs (1 model hour, history off) | s per model day, 96 ranks on a shared node: 4x24 4121, 8x12 4279 and 7097, 12x8 5565 and 11040, 6x16 5632; 12x16 on 2 nodes 5802; 8x6 (48 ranks) 12222. Same layout varies up to 2x on shared nodes. Results are reproducible per layout but differ between layouts (fingerprints). 192-rank whole-node runs still queued |
| 4 Dec 2026 | N4e repeats (first round + r4x24d) | fastest / median s per model day at 96 ranks, one shared Turin node: 4x24 4121 / 4228 (3 runs), 8x12 4279 / 4330 (3), 12x8 4413 / 5565 (3), 3x32 4747 (1), 6x16 5632 / 5890 (2); 12x16 on 2 nodes 5802; 8x6 (48 ranks) 12222. 2x48 hung until its 2.5 h time limit (TIMEOUT). Interim choice: 4x24 or 8x12 at 96 ranks, about 1.15 h wall and 110 core-h per model day. Remaining repeats and whole-node runs still queued |
| 5 Dec 2026 | N4 recommendation | 4x24 at 96 ranks on one shared Turin node: fastest / median 4121 / 4228 s per model day (about 1.15-1.2 h, 110-113 core-h). 8x12 4279 / 4876 (4 runs), 12x8 4413 / 5943 (4), 6x16 5031 / 5632 (3), 3x32 4747 (1). More nodes or 192 ranks gave no gain; 48 ranks is 3x slower |
| 6 Dec 2026 | N5a fixes for the D1 north-edge jet and D2 night-time surface jets (4 one-day runs) | done: sponge run completed (D2 fast cells 1.5k vs 23k baseline); blend, blendsm and all blew up at hours 17-18; blendsm and all identical, so the croco.in child sponges seem not to act |
| 6 Dec 2026 | N5c read-only check of the sponge settings and of how the D2 jets start | done: SPONGE_GRID is compiled, so croco.in sponge lines are ignored; D2 jets are interior, top few metres over 500-600 m water, weak wind; children have no lateral viscosity and zero background mixing |
| 6 Dec 2026 | N6a explicit viscosity and background mixing (1 build, 4 one-day runs on the blendsm grids) | done: akv identical to blendsm (Akv_bak unused under KPP) and blew up at hour 17.5; visc (D1 10, D2 2 m2/s), visc_hi (20 / 5) and visc_akv all finished the day. D1 edge jet gone (D1 max 1.0 m/s at hour 24). D2 jets held at 5-9k cells > 1.5 m/s (surface p99 2.2) with visc, 23k with visc_hi. Cost unchanged (about 1.05 h per day) |
| 7 Dec 2026 | N7a 3-model-day run with the visc setup | done (3.0 h wall, 1.0 h per model day, restart written): no blow-up and D1 clean (max 1.2 m/s), but the D2 surface jets grew on day 2 to 40-53k cells > 1.5 m/s (surface p99 up to 4.3 m/s), 29k at hour 72. Same jets as the offline D2 (croco-child-d2), which its Fix A (boundary nudging 2 h in / 1 day out, no second tide) removed |
| 8 Dec 2026 | N8a offline Fix A nudging on the online D2 (two 3-day runs) | done: **the D2 jets are gone.** nudge (D2 nudg_cof 2 h in / 1 day out, viscosity D1 10 / D2 2 m2/s): no D2 cell > 1.5 m/s after hour 3, D2 max 0.25 m/s at hour 72, D2 vs D1 box-mean sea level rms 3.7 mm (N7: 68 mm). nudge_novisc: D2 also clean (max 0.54 m/s, rms 2.6 mm) but the D1 north-edge jet returns (1.3-1.9 m/s at the edge), so viscosity stays. Wall time 4.3 h for 3 days (N7 3.0 h on another node) |
| 8 Dec 2026 | **Working setup:** blendsm grids, UV_VIS2 build (4x24, 96 ranks), VISC2 D0 0 / D1 10 / D2 2 m2/s, D2 nudg_cof 0.0833 1 0.0833 1, dt 60 / 5 / 1.67 s | adopted |
| 10 Dec 2026 | N9a 3-day online-nested NPZD test (jobs 57561894-96) | done: no blow-up, bio finite on all grids, **physics bit-identical to N8 on D0, D1 and D2**. Small negatives remain: NO3 min -0.0018 (D0), -0.017 (D1, 574 cell-records < -1e-3), -0.004 (D2, 148); O2 -0.14 in D1 (8). Wall 33,587 s vs N8 15,545 s: about 2.2x (one run per node, node noise up to about 40%) |
| 10 Dec 2026 | N9c where the bio negatives are (job 57629366) | done: all within 0-3 cells of an open edge (D0 100%, D1 78% within 3 and 100% within 10, D2 57% / 100%), mostly near the bottom in D1 and D2 (48% and 84% in the bottom 3 levels). A boundary effect (edge values set after the positivity clip), not an interior bio problem. Gage decided to leave them (the outer 10 cells sit in the sponge and are excluded from analysis) |
| 12 Dec 2026 | N10a time-step test: D1 10 s and D2 2-2.5 s against N8, judged against layout noise with a pass rule fixed in advance (asked by Gage: no loss of accuracy or reproducibility) | Done (jobs 57759686-92). D1 10 s blew up in all three runs (VMAX 392 m/s, IINT 524): D1 stays 5 s. D2 2.5 s (57759689): stable; D0 and D1 bit-identical to N8 (one-way nest); D2 difference from N8 below layout noise at 24/48/72 h (ratios SST 0.82/0.50/0.30, speed 1.12/0.36/0.17, sea level 0.22/0.29/0.21), box SST diff -0.041/+0.002/-0.001 C; D2-vs-D1 sea level rms 4.9 mm (noise run 3.8 mm); wall 2.44 h for 3 days. The printed VERDICT false came from 0/0 = NaN on D0, fixed in n10_dt.py. No cell > 1.5 m/s after hour 12 (records are 3-hourly). D2 2.5 s passes all three parts of the rule and is adopted. |
| 13 Dec 2026 | N11a month check (Gage chose both time steps side by side): July 2024 at D2 1.67 s and 2.5 s, 31 days each, comparison by a rule fixed in advance (monthly-mean D2 maps within 1.5x N10 layout noise, box SST and temperature profile within 0.05 C, D0/D1 bit-identical, D2 follows D1 within 1 cm) | Submitted 13 Dec: dt167 57820190, dt25 57820191, compare 57820192; forcing from N8 (nb32 2024-07 run 56848427); batch limit 336 h. Result 15 Dec: both finished (wall 31.7 h vs 25.3 h, 2.5 s 20% less wall time); D2 clean all month (max 0.82 m/s after day 1); both runs show the same D1 currents > 1.5 m/s on days 27-30 (up to 2.09 m/s, 2457 cells), so rule part 1 fails for both and is not a D2 time-step effect; comparison stopped by design. N11c locates them and reruns parts 2-4 |
