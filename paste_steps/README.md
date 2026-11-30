# Paste steps

The exact shell blocks pasted on the Ibex login node. Each is safe to paste whole; the
output is pasted back into the project thread for review.

| Step | File | Status | What |
|---|---|---|---|
| N1 | [step_N1_inventory.sh](step_N1_inventory.sh) | ready | Writes `~/n1_inventory.py` (hash-checked) and runs it. Read-only; the full output is also saved to `~/n1_inventory_out.txt` |

The Python inside each step is identical to the file in [`../scripts/`](../scripts/).
