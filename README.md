# CROCO online nesting: D0 > D1 > D2 (AGRIF)

One CROCO run with three nested grids around the KAUST reefs and Al Fahal reef, central
Red Sea: D0 (~1 km, the parent), D1 (~200 m) and D2 (~40 m), each on its newest
remove-restore multibeam bathymetry, coupled online with AGRIF. First goal: find the
best CPU count and MPI layout on Ibex.

- [Plan and design](docs/PLAN.md)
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
| 1 Dec 2026 | N3c three 2-hour variants: D2 dt 1.67 s, D2 NDTFAST 45, D0 > D1 only | ready to paste |
