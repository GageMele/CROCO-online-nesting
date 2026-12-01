# Plan: online (AGRIF) D0 > D1 > D2 nesting and its MPI benchmark

Written 30 November 2026. Status: **N1 and N2 done (grids v2 in `ONLINE_NEST_R1/grids_v2/SET`); N3 AGRIF build and child initial files done; the first smoke run blew up in D2 after 51 model minutes (D2 dt 2.5 s), N3c tests a shorter D2 step, a shorter barotropic step, and D0 > D1 alone.**

## What was asked

> Test a full online model with the three domains incorporated (D0, D1 and D2), using
> the newest bathymetry for each (the remove-restore bathymetry that integrates
> multibeam data). Run tests to figure out optimal CPU use and MPI configurations.

(Gage, 30 November 2026. The biogeochemistry part of the same message is handled in
CROCO-biogeochemical-coupling.)

## Design

One CROCO executable runs all three grids together through AGRIF (`#define AGRIF`).
The parent gives each child its boundary values every parent barotropic step, so no
boundary files are made for D1 or D2.

| | D0 (root) | D1 (level 1) | D2 (level 2) |
|---|---|---|---|
| Resolution | ~1 km (1/103.8° × 1/112°) | ~200 m (refinement 5) | ~40 m (refinement 5) |
| Interior cells (xi × eta) | 576 × 448 (fixed) | **360 × 505** (v2; croco_pytools moved the edges, see below) | **260 × 420** (v2; pytools moved the south edge one more D1 cell; the requested box is inside with 27-282 m to spare) |
| Position | 35.20–40.75 °E, 20–24 °N | D0 psi cells i 343–415, j 206–307: 38.5049–39.1987 °E, 21.8393–22.7411 °N | D1 psi cells i 201–253, j 195–279 (from the corners on the real D1): 38.8923–38.9925 °E, 22.1875–22.3375 °N (requested corners 38.8926–38.9917 °E, 22.1900–22.3367 °N, all inside) |
| Bathymetry | **grid B**: whole Red Sea multibeam + Allen merged into GEBCO_2026 by remove-restore (`WORK/REDSEA_BATHY_R1/d0_grid`, job 56463140) | `topo_newbathy_merged.nc`: the reef remove-restore gap-filled product (37 m) padded with GEBCO, the source of D1 grid B | same file as D1 (as the offline D2 grids) |
| Vertical | 32 levels, θs 7, θb 2, hc 200 m | same (AGRIF requires it) | same |
| Time step | 60 s | 5 s (time refinement 12) | 2.5 s (refinement 2); 1.67 s (3) as the safe option |
| Open boundaries | north and south (GLORYS, TPXO tides) | all four from D0 (AGRIF) | all four from D1 (AGRIF) |
| Surface | ERA5 online bulk | ERA5 online bulk on its own grid | same |

Why these sizes:

- AGRIF needs the child's psi points on the parent's psi points, an odd refinement
  (3 or 5), and the same vertical levels. 1 km → 200 m → 40 m is 5 and 5, the
  same resolutions as the offline D1 and D2.
- CROCO splits **every grid** into the same `NP_XI × NP_ETA` tiles, and all ranks
  work on one grid at a time. So the MPI layout has to suit all three grids.
  360 × 480 divides by 4, 6, 8, 12 and 24 in xi and by 4, 8 and 16 in eta, like D0.
  N1 showed CROCO 2.1.3 allows uneven tiles, so D2 keeps the requested box at
  260 × 410 (edges within 0.15 km of the requested corners).
- `EXACT_RESTART` cannot be used with AGRIF in CROCO 2.1.3, so the AGRIF build drops it.
- D1 keeps the offline D1 settings (GSHHG land mask, hmin 5 m); D2 keeps the offline D2
  land mask from the reef bathymetry, with hmin 5 m (the h5 grid met the rx0 target).
- N2 v1 findings (croco_pytools `easygrid.AGRIFgrid` and `grid_tools.py`):
  1. pytools moves a child edge outwards, one parent cell at a time, while the parent land
     mask changes across it. D1 went from D0 psi j 207–303 to 206–307 (360 × 505, about 5 %
     more D1 cells). We keep that. Because D1 then starts 5 D1 cells further south, the v1
     D2 indices (relative to D1) put D2 about 1 km south of the requested box. v2 computes
     the D2 indices from the requested corners on the real D1 grid.
  2. pytools sets a child's `hmin` to the parent's minimum depth (`hmin = np.nanmin(prt.h)`),
     which gave 9.62 m on D1 and D2 and filled the reef flats. v2 runs `make_grid.py` from a
     copy of `prepro/` with that one line taking `hmin` from `grid.ini` (5 m). The 20-cell
     merge zone still brings the child depth to the parent's at the boundary.
- The D1 box is the offline D1 box moved onto D0's lattice (at most 1.3 km
  difference on any side).

Tides: only D0's open boundaries get TPXO. The children get the tide through their
AGRIF boundaries. This removes the double tide found in the offline D2 test, provided
CROCO's tide code skips child grids; N1 checks that in the source.

One-way nesting first (AGRIF default). Two-way (`AGRIF_2WAY`) is one benchmark case.

## Cost estimate (before any test)

Work per model day ≈ cells × levels × steps:

| Grid | Cells × 32 levels | Steps per day | Share |
|---|---:|---:|---:|
| D0 | 8.3 M | 1,440 | 5% |
| D1 | 5.5 M | 17,280 | 41% |
| D2 (240 × 400) | 3.1 M | 34,560 | 47% |
| AGRIF exchange and interpolation | | | ~7%+ |

From the offline speed tests (D2: 1,541 s per model day at 96 ranks for 3.3 M cells at
2 s), the coupled model should need roughly **2,500–3,500 s per model day on one Turin
node with 96 ranks**, before AGRIF overhead is measured. That is about 20–30 hours per
model month.

## Benchmark design (steps N4–N5)

All on Turin (`cpu_amd_epyc_9655`, 192 cores), one rank per core, `--cpu-bind=cores`,
the singleton-lane pattern of the D0 and D2 speed tests, 1 model day per run with
6-hourly history and daily averages on all three grids. Timing from the time-stamped
`croco.out` after the first 10% of steps.

| Group | Runs | Question |
|---|---|---|
| Ranks | 48, 64, 96, 128, 192 on one node | Where does scaling stop? |
| Layout at 96 and 192 | e.g. 12 × 8, 6 × 16, 24 × 4, 12 × 16, 24 × 8 | Which tile shape suits all three grids? (D2 offline: keep tiles ≥ 32 wide in xi) |
| Repeat | best layout twice | Node-sharing noise (was 9% for D2) |
| Two nodes | 2 × 96 | Multi-node was 1.5–4× slower for D0 alone; check once |
| Time step | D2 at 2.5 s vs 1.67 s; D1 at 5 vs 6 s | Cost of the safe step |
| Output | output off | Cost of writing three grids |
| Two-way | `AGRIF_2WAY` on | Cost of feedback |

Land-tile removal (`MPI_NOLAND`) exists in this version but would have to suit all three grids; not tried at first.

## Steps

| Step | What | Where |
|---|---|---|
| N1 (done) | Read-only inventory: CROCO version and AGRIF pieces, uneven-tile rule, tide guards, croco_pytools AGRIF support, grid B and the reef bathymetry, start states, forcing | login node |
| N2 | Build the D1 and D2 AGRIF grids with croco_pytools (`is_agrif`, `agrif_level` 1 and 2), check psi alignment, edge depths against the parent, `rx0`; write `AGRIF_FixedGrids.in` for two levels | one short job |
| N3 | Compile one AGRIF executable (R4 source + `AGRIF`, D0 param sizes, one layout); 2-model-hour smoke run | build job + one run |
| N4 | Builds for every layout; the 1-day benchmark runs | jobs, singleton lane |
| N5 | Timing table, recommendation, and a 1-month test at the chosen layout | jobs |

## Risks known now

- The croco_pytools page warns that `AGRIF_FixedGrids.in` is only written correctly for
  one zoom level; the two-level file is written by our script.
- Cold starts on the new bathymetry have blown up before (D0 grid B over the deepened
  shoal at 39.14 °E 20.85 °N; two D1 cold starts at 5 s). The benchmark starts D0 from a
  grid B state that already ran.
- The child initial states must be files on the AGRIF grids (`croco_ini.nc.1`, `.nc.2`):
  CROCO 2.1.3 is built without `AGRIF_ADAPTIVE`, so `zoom.F` calls `get_initial` for each
  child and does not fill it from the parent. N3 interpolates them from the D0 state at
  the start time.
- Jobs for other threads are in the queue; this work only adds its own jobs and only
  writes under `WORK/ONLINE_NEST_R1`.
