# Paste steps

The exact shell blocks pasted on the Ibex login node. Each is safe to paste whole; the
output is pasted back into the project thread for review.

| Step | File | Status | What |
|---|---|---|---|
| N1 | [step_N1_inventory.sh](step_N1_inventory.sh) | done 30 Nov | Writes `~/n1_inventory.py` (hash-checked) and runs it. Read-only; the full output is also saved to `~/n1_inventory_out.txt` |
| N2 | [step_N2_grids.sh](step_N2_grids.sh) | ready | Writes `~/n2_grids.py` (hash-checked), runs `check` (read-only source and start-state answers, saved to `~/n2_check_out.txt`), then `submit` (queues one 1-core grid job, ~10 min, writes only under `WORK/ONLINE_NEST_R1`). Pasting again only refuses to resubmit |
| N2b | [step_N2b_grid_status.sh](step_N2b_grid_status.sh) | repeatable | Grid job state, the review numbers and `AGRIF_FixedGrids.in`. Read-only |

The Python inside each step is identical to the file in [`../scripts/`](../scripts/).
