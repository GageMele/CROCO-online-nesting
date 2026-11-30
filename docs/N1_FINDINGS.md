# Step N1 findings (inventory, 30 November 2026)

Pasted output reviewed 30 November, 18:00 Riyadh. Read-only; nothing was written on Ibex.

## CROCO source (the R4 and D1 builds use the same source)

| Question | Answer | Consequence |
|---|---|---|
| Version | CROCO **2.1.3** (`croco.in` header) with `AGRIF/` and `MPI_NOLAND/` folders | AGRIF is available without a new download |
| Does `jobcomp` build AGRIF? | Yes: it detects `AGRIF` in the keys, builds `libagrif` with `-DAGRIF_MPI` and uses `Makedefs.generic.AGRIF` | Same build script as R4, only cpp keys change |
| `AGRIF_FixedGrids.in` format | `imin imax jmin jmax spacerefx spacerefy timerefx timerefy`, counts of children per parent, coordinates relative to each parent | The two-level file can be written by us (pytools only writes one level) |
| **`AGRIF` with `EXACT_RESTART`** | `#error "AGRIF with EXACT_RESTART is not yet implemented"` (cppdefs_dev.h:1019) | The AGRIF build must drop `EXACT_RESTART`, which every D0/D1/D2 build uses. Restarts of the nested run will not be bit-exact; fine for benchmarks, to be checked for production |
| Uneven MPI tiles | Allowed: `MPI_Setup.F` uses `chunk_size = ceil(L / NP)` with a margin | D2 can keep the requested box (260 × 410); no need to shrink it to 240 × 400 |
| Child boundary schemes | Defaults in cppdefs_dev.h: `AGRIF_OBC_*` on all four sides, `AGRIF_FLUX_BC`, `AGRIF_OBC_M2SPECIFIED`; with `AGRIF_2WAY` also M3/T specified, otherwise M3 and T Orlanski | Children get no boundary file |
| `MPI_NOLAND` | Present in this version; no AGRIF guard found in the headers | Not tried; land-tile removal would have to suit all three grids at once |
| Tide code and children | `set_tides.F` does not exist in 2.1.3; tides go through `clm_tides.F` and `get_tides.F`; `zetabc.F` has an `AGRIF_Root()` branch | Step N2 greps the call sites to confirm the tide is not added again on D1/D2 |
| Child initial state | `zoom.F` has `initzeta`, `initubar`, `initu`, `initt` interpolation procedures | Step N2 checks whether children can start from the parent without their own initial files |

## croco_pytools (pinned copy, `make_grid.py` 2f0cfed48fa8)

Supports AGRIF zooms: `[Zoom_Options] is_agrif / agrif_level`, `[Grid_Zoom_Agrif] coef imin imax jmin jmax`
(psi corner indices in the parent), writes `croco_grd.nc.<level>` and a one-level `AGRIF_FixedGrids.in`.
Example: `Examples/benguela/benguela_zoom_agrif.ini`.

## Grids and bathymetry

| | File | Check |
|---|---|---|
| D0 grid B | `WORK/REDSEA_BATHY_R1/d0_grid/B_merged/CROCO_FILES/croco_grd_d0_merged.nc`, SHA256 `584e9456…` | 576 × 448, psi lattice equal to the planned one to 7e-15°, 53.2% land, h 10–2,675 m |
| Reef bathymetry (D1, D2) | `WORK/D1_NEWBATHY_R1/topo_newbathy_merged.nc`, `745cc583…`, 0.000368° (~37 m), 38.450–39.250 °E, 21.800–22.750 °N | Covers the planned D1 box (38.505–39.199 °E, 21.848–22.705 °N) |
| Offline D1 grid B | 361 × 473, 199.5 m, hmin 5, 24.3% land | Settings reused for the AGRIF D1 |
| Offline D2 h2/h5 | 256 × 408, 39.9 m, all water | Settings reused for the AGRIF D2 |

## Start states and forcing

- `gb19` (grid B from 2019) had reached 2020-03; its 2026 months are queued.
- `nb32` (grid B, 32 levels, from the end of 2022) passed 2023-01 to 03 by 29 November; N2 lists its months.
- July 2022 GLORYS, ERA5 and D1 tides exist, but there is no grid B state for July 2022.
- Decision for the benchmark: start from an `nb32` month-start restart (grid B, already stable), see N2.

## Machine

Turin partition: 50 nodes, 6,650 of 9,600 cores busy at the time. Other threads' jobs (D0B, D2_BENCH_B, S5L) are queued
and are not touched. 17.3 TB free.
