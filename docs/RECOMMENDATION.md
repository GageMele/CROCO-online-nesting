# Online nest D0 > D1 > D2: recommended setup (10 December 2026)

Result of steps N1 to N9 (details in the [status table](../README.md#status) and the
[paste steps](../paste_steps/README.md)). All tests start on 1 July 2024 from the nb32 D0 restart
(`D0_NB32_2023_R1/runs/2024-06/56622843/croco_rst.nc`, record 2).

## Setup

| Item | Setting | Why (step) |
|---|---|---|
| Nesting | AGRIF one-way (`AGRIF` defined, `AGRIF_2WAY` not), `EXACT_RESTART` off | N3 |
| Grids | D0 576 × 448 (1 km), D1 360 × 505 (200 m), D2 260 × 420 (40 m), 32 levels, θs 7, θb 2, hc 200 m, Vtransform 2 | N2d |
| Child depths | "blendsm": D1 depths blended to D0 over its outer 20 cells (rx0 ≤ 0.195), D2 blended to D1 over 20 cells and smoothed to rx0 ≤ 0.12 | N5 |
| Time steps | D0 60 s; D1 5 s (refinement 12); D2 2.5 s (refinement 2 in D1); NDTFAST 30 | N10: D1 10 s still blows up with the N6/N8 fixes (VMAX 392 m/s within minutes). D2 2.5 s is stable, leaves D0 and D1 bit-identical, and its D2 difference from the 1.67 s run is smaller than the layout noise at 24/48/72 h (ratios 0.17–1.12, shrinking with time); box SST within 0.04 °C; D2-vs-D1 sea level rms 4.9 mm; no cell > 1.5 m/s after hour 12. The rule was fixed before the runs. Confirmed over a full month (N11, July 2024, side by side with 1.67 s): monthly-mean D2 differences 0.004 C SST, 0.002 m/s speed, 0.1 mm sea level; temperature profile within 0.003 C; 20 % less wall time. |
| Lateral viscosity | `UV_VIS2` compiled; VISC2 D0 0, D1 10, D2 2 m²/s | N6: stops the blow-up and the D1 north-edge jet; 20 / 5 was worse for D2 |
| D2 boundary nudging | `nudg_cof` 0.0833 1 0.0833 1 (2 h in, 1 day out) in croco.in.2 | N8: removes the D2 surface jets; D2 sea level follows D1 within 3.7 mm rms |
| MPI | 96 ranks on one Turin node, 4 × 24 (built per layout: AGRIF uses one split for all grids) | N4: fastest of 9 layouts; 2 nodes were slower |
| Biology (optional) | D0 NPZD G3k (BIOLOGY, BIO_NChlPZD, OXYGEN, WENO5, FCT and positivity edits) built into the same source | N9 |

Settings in croco.in that this build **ignores**: the `sponge:` line (`SPONGE_GRID` sizes the sponge from the grid)
and `vertical_mixing:` Akv_bak / Akt_bak (KPP sets its own background). Changing them has no effect (N5, N6).

## Results

- **Physics, 3 model days (N8 "nudge", job 57423111):** no blow-up; D1 maximum about 1.2 m/s, no cell above
  1.5 m/s after hour 12; D2 maximum 0.25 m/s at hour 72; D2 box-mean sea level vs D1 rms 3.7 mm (correlation 0.999).
- **With NPZD (N9, job 57561896):** physics bit-identical to N8 on all three grids; every bio tracer finite.
  Small negatives (NO3 down to −0.017, O2 −0.14 in D1) occur only within 10 cells of an open edge, mostly near the
  bottom (N9c). Gage decided on 10 December to leave them: those cells sit in the sponge and are excluded from analysis.
- Different MPI layouts give chaotically different (but equally valid) answers; the same layout reproduces exactly.

## Cost and storage

| | Wall time per model day (96 ranks) | Per model year, one node |
|---|---|---|
| Physics, D2 1.67 s | 1.0–1.4 h (node-dependent) | 15–21 days |
| Physics, D2 2.5 s (adopted) | 0.81 h measured (one run); about 0.8–1.1 h expected | 12–17 days |
| With NPZD | about 2.2× physics (one run at 1.67 s); about 1.8–2.4 h expected at 2.5 s | 27–37 days |

Work share by cells × steps: D2 about 62%, D1 34%, D0 4%.

Output per model month (measured): D0 6-hourly about 33 GB, D1 6-hourly about 20 GB, D2 hourly 3D about 62 GB; NPZD
roughly doubles it. Five years with NPZD and full output is about 12 TB; daily 3D and bio averages with hourly surface
fields only bring it to about 3–5 TB.

## Production plan

1. Run years **in parallel**, one node per stream: each year starts from the standalone D0 run's restart about one
   month early (D1 and D2 interpolated from it, as in N3/N9), and that month is discarded as child spin-up. Five years
   take about the time of one year plus a month, for about 8% more compute.
2. Time steps tested (N10): D2 2.5 s adopted (about 20–25% faster, accuracy within layout noise); D1 10 s rejected
   (unstable). A smaller D2 remains an option if its outer parts are not needed.
3. Before production: the month-long check (N11) found a D1 surface jet next to D1's south edge on days 27-30
   (up to 2.09 m/s, parent 0.6 m/s, calm wind), the same in both time-step runs. N12 tests Fix A nudging on D1.
